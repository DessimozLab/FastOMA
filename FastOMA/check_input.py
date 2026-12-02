import sys
import os
import collections
import logging

from ete3 import Tree
from Bio.Data.IUPACData import extended_protein_letters, unambiguous_dna_letters, unambiguous_rna_letters

from . import _utils_roothog, logger
from .zoo.wrappers.clusterers import CLUSTERERS, DEFAULT_CLUSTERER, find_clusterer
from . import __version__ as fastoma_version
from .logging_setup import setup_logging

"""

fastoma-check-input --proteomes proteome --species-tree species_tree.nwk --out-tree species_tree_checked.nwk --hogmap hogmap -vv

"""


def check_proteome_files(proteome_folder):
    proteome_files = os.listdir(proteome_folder)
    logger.info("There are %d files in the proteome folder.", len(proteome_files))
    proteomes = _utils_roothog.list_proteome_files(proteome_folder)

    hidden = [i for i in proteome_files if _utils_roothog.is_hidden_file(i)]
    if hidden:
        logger.info("Ignoring hidden files in the proteome folder: %s", hidden)
    not_fa = [i for i in proteome_files if not _utils_roothog.is_hidden_file(i) and not (i.endswith(".fa") or i.endswith(".fasta"))]
    if not_fa:
        logger.warning("We expect that only fa/fasta files are in the proteome folder. Better to remove these %s", not_fa)

    fa_fasta = [ext for _, ext in proteomes]
    if len(fa_fasta) <= 2:
        logger.error("There are not enough proteomes in the folder ")
        logger.error("Check input failed. FastOMA halted!")
        return False

    if len(set(fa_fasta)) > 1:
        logger.warning("We expect that all fasta files are with the same format either fa or fasta, we won't include some of them %s.", proteome_files)
        return False

    species_names = [species_name for species_name, _ in proteomes]
    return species_names


# letters that only occur in protein sequences (not ACGTU, not N), in both cases so that the sequences need
# not be upper-cased before counting
_AA_ONLY = "".join(sorted(set(extended_protein_letters) - set(unambiguous_dna_letters)
                          - set(unambiguous_rna_letters) - set("N")))
_AA_ONLY_BYTES = (_AA_ONLY + _AA_ONLY.lower()).encode()
_WHITESPACE_BYTES = b" \t\r\n\v\f"


def scan_proteome(path):
    """the protein ids, the number of residues and the number of amino-acid residues of a FASTA file.

    A protein id is the part of the header before the first whitespace, as in Bio.SeqIO (SeqRecord.id).
    Lines before the first header are ignored, as in Bio.SeqIO. The file is processed as bytes with whole-
    file operations: Bio.SeqIO, and counting residues in python, are too slow for hundreds of proteomes."""
    with open(path, "rb") as fh:
        data = fh.read()
    ids = []
    seq_lines = []
    for line in data.split(b"\n"):
        if line.startswith(b">"):
            fields = line[1:].split(None, 1)
            ids.append(fields[0].decode("utf-8", errors="replace") if fields else "")
        elif ids:
            seq_lines.append(line)
    seq = b"".join(seq_lines).translate(None, _WHITESPACE_BYTES)
    num_aa = len(seq) - len(seq.translate(None, _AA_ONLY_BYTES))
    return ids, len(seq), num_aa


def check_proteome(species_names, proteome_folder):
    isOk = True
    num_prots_all = 0
    extensions = dict(_utils_roothog.list_proteome_files(proteome_folder))
    for species_name in species_names:
        prot_recs_ids, num_residues, total_aa = scan_proteome(
            os.path.join(proteome_folder, species_name + "." + extensions[species_name]))
        if len(prot_recs_ids)!= len(set(prot_recs_ids)):
            logger.error("It seems that at least of the protein id in fasta file %s is repeated. Note that only part of a fasta record before space is considered.",species_name)
            logger.error("Check input failed. FastOMA halted!")
            return False
        for prot_rec_id in prot_recs_ids:
            if len(prot_rec_id) > 60:   # todo 85 is the limit without considering ||s.
                logger.error("The protein ID %s is too long in species %s.fa, which should be changed. Please make sure it will be still unique.", prot_rec_id, species_name)  # (root cause issue due to truncation by fastTree)
                logger.error("Check input failed. FastOMA halted!")
                return False

        # check that at least 20% of all residue are not DNA/RNA characters (as a check for protein sequences)
        if num_residues == 0:
            logger.error("The proteome %s/%s.fa contains no sequences.", proteome_folder, species_name)
            logger.error("Check input failed. FastOMA halted!")
            return False
        if total_aa / num_residues < 0.2:
            logger.error("Looks like genomics sequences used in '%s'. Proteome contains only %.1f%% amino acids letters.", species_name,  100 * total_aa / num_residues)
            return False

        num_prots = len(prot_recs_ids)  # >EP00159_Fonticula_alba_P004948_XP_009497064.1_small_nuclear_ribonucleoprotein_B_and_B'_Fonticula_alba||691883||1155004948
        num_prots_all += num_prots
        # todo , check duplicated Ids should it be done on all species ?

        if num_prots <= 2:
            logger.error("The input proteome looks empty or too few proteins or Bio.SeqIO couldn't read it, %s/%s.fa", proteome_folder, species_name)
            isOk = False

    # todo write new protoems with cleaned record ids, keep the mapping, to be used in orthoxml writing
    # use the mapping back for orthoxml
    logger.info("There are %d proteins in total in the input proteome folder.", num_prots_all)
    return isOk


def check_hogmap_files(hogmap_folder):
    hogmap_files = os.listdir(hogmap_folder)
    logger.info("There are %d files in the hogmap folder.", len(hogmap_files))
    hogmap_files = [i for i in hogmap_files if not _utils_roothog.is_hidden_file(i)]
    not_hogmap = [i for i in hogmap_files if not i.endswith(".hogmap")]
    if not_hogmap:
        logger.warning("We expect that only hogmap files are in the %s folder. Better to remove these %s",
                       hogmap_folder, not_hogmap)

    # <species>.<fasta extension>.hogmap; the species name itself may contain dots
    species_hogmaps = [i[:-len(".hogmap")].rpartition(".")[0] for i in hogmap_files if i.endswith(".hogmap")]
    logger.info("There are "+str(len(species_hogmaps))+" hogmaps.")
    return species_hogmaps


def check_speciestree_internalnode(species_tree):
    # All the internal node of the input species tree should have a name
    internal_node_name = []
    for node in species_tree.traverse(strategy="postorder"):
        if not node.is_leaf():
            if (not node.name) or len(node.name) < 1:
                logger.warning("one of the internal node in species tree doesn't have a name. we'll update the species tree.")
            else:
                internal_node_name.append(node.name)

    if len(internal_node_name) != len(set(internal_node_name)):
        logger.warning("All the internal node names should be unique. One of the internal node is repeated:")
        logger.warning([item for item, count in collections.Counter(internal_node_name).items() if count > 1])
        logger.warning("We'll change the internal node names.")
    return 1


def check_speciestree_leaves(species_tree, species_names):
    leaves_name = [i.name for i in species_tree.get_leaves()]
    logger.info("The species tree has %d leaves.", len(leaves_name))
    if len(set(leaves_name)) != len(leaves_name):
        logger.error("Leaves name should be unique in the species tree. You may try ete3 prune")
        logger.error("Check input failed. FastOMA halted!")
        return False

    species_names_not_intree = [i for i in species_names if i not in leaves_name]
    if species_names_not_intree:
        logger.error("These species are not in the species tree:\n %s", "\n ".join(species_names_not_intree))
        logger.error("This is a tree template:  ((AQUAE,CHLTR)inter1,MYCGE)inter2; for proteome folder with these three files:  AQUAE.fa  CHLTR.fa  MYCGE.fa. ")
        logger.error("Check input failed. FastOMA halted!")
        return False

    leaves_tree_not_proteome = [i for i in leaves_name if i not in species_names]
    if leaves_tree_not_proteome:
        logger.warning("there are %d leaves in the species tree that there is no proteome. So we will discard them.", len(leaves_tree_not_proteome))
    return True


def check_omamer_db(omamerdb_adress=None):
    if omamerdb_adress is None:
        logger.warning("omamer_db not passed. will assume you know what you are doing.")
        return True

    if os.path.exists(omamerdb_adress):
        if os.path.getsize(omamerdb_adress) > 10000:  # 3 bytes
            omamerdb = True
            # todo we can do some checks on version omamer v2
        else:
            logger.warning("The omamer db looks very small. are you sure it is correct?"+omamerdb_adress)
            omamerdb = False
    else:
        omamerdb =False
        logger.info("OMAmer db does not exist.")

    return omamerdb


def add_internal_node_prune(species_tree, species_names, out_fname):
    # add name for the internal, if no name is provided, removintg special chars
    counter_internal = 0
    # names already given in the final tree; leaf names count as taken: an internal node named like a
    # species would make the names ambiguous (pruning by name fails, and per-level pickle files are named
    # after the nodes)
    node_names = set(species_tree.get_leaf_names())
    # generated names must also avoid the original names of nodes visited later, otherwise a supplied
    # label would end up on a different clade
    reserved = node_names | {n.name for n in species_tree.traverse() if n.name}

    def numbered(prefix):
        nonlocal counter_internal
        while True:
            candidate = prefix + str(counter_internal)
            counter_internal += 1
            if candidate not in node_names and candidate not in reserved:
                reserved.add(candidate)
                return candidate

    for node in species_tree.traverse(strategy="postorder"):
        if not node.is_leaf():
            node_name = node.name
            cleaned = ''.join(e for e in node_name if e.isalnum() or e in ("_", "-"))  # removing special chars

            if len(node_name) < 3 or node_name in node_names or len(cleaned) < 3:
                node.name = numbered("internal_")
                logger.debug("The internal node name '%s' was too short, repeated or made of special chars, "
                             "it is changed to '%s'", node_name, node.name)
            elif cleaned != node_name:
                # the cleaned name must not take another node's original name either (this node's own
                # original name has special chars, so it can't be the one found in `reserved`)
                node.name = numbered(cleaned + "_") if cleaned in node_names or cleaned in reserved else cleaned
                reserved.add(node.name)
                logger.debug("The internal node name has special chars or repeated '%s' which is changed to '%s'",
                             node_name, node.name)
            node_names.add(node.name)

    logger.info("The species tree has %d leaves", len(species_tree))
    species_tree.prune(species_names)  # , preserve_branch_length=True)
    logger.info("After pruning, the species tree has %d leaves", len(species_tree))

    species_tree_output = "./species_tree_checked.nwk"
    species_tree.write(format=1, format_root_node=True, outfile=out_fname)
    logger.debug("The new species tree is written %s", out_fname)

    return species_tree


def check_splice(isoform_by_gene_all):
    total_genes = 0
    total_isoforms = 0
    spliced_species_num = 0
    for sp, isoforms in isoform_by_gene_all.items():
        if isoforms:
            spliced_species_num+=1

            for isoform in isoforms:
                if len(isoform)>1:
                    total_isoforms+=len(isoform)
                    total_genes+=1

    logger.debug("For "+str(spliced_species_num)+"  species, out of "+str(len(isoform_by_gene_all))+" , we have splice files.")
    if total_genes ==0:
        logger.error("No splice information found. It could be that each line of  splice files has only one item. Make sure that the splitter in each line is semicolon ; . Or the splice folder is empty. You need to delete the empty splice folder. FastOMA check input failed! Exiting...")
        sys.exit(1)

    logger.debug("In total, for "+ str(total_genes)+" genes, we have " + str(total_isoforms)+"  splices.")


def fastoma_check_input():
    import argparse
    parser = argparse.ArgumentParser(description="checking parameters for FastOMA")
    parser.add_argument("--version", action="version", version="FastOMA v"+fastoma_version)
    parser.add_argument("--proteomes", required=True, help="Path to the folder containing the input proteomes")
    parser.add_argument("--species-tree", required=True, help="Path to the input species tree file in newick format")
    parser.add_argument("--out-tree", required=True, help="Path to output file for sanitised species tree. ")
    parser.add_argument("--splice", help="Path to the folder containing the splice information files")
    parser.add_argument("--hogmap", help="Path to the folder containing the hogmap files")
    parser.add_argument("--omamer_db", help="Path to the omamer database")
    parser.add_argument("--denovo", action="store_true",
                        help="the rootHOGs are inferred by de-novo clustering (see --clusterer) instead of OMAmer, "
                             "so neither an OMAmer db nor hogmaps are needed")
    parser.add_argument("--clusterer", choices=CLUSTERERS, default=DEFAULT_CLUSTERER,
                        help="tool used for the de-novo clustering (default: mmseqs)")
    parser.add_argument('-v', action="count", default=0, help="Increase verbosity to info/debug")
    conf = parser.parse_args()  # conf_check_input

    setup_logging(conf.v)
    logger.debug("Arguments: %s", conf)

    species_names = check_proteome_files(conf.proteomes)
    if not species_names:
        logger.error("Halting FastOMA because of invalid proteome input data. FastOMA check input failed! Exiting...")
        sys.exit(1)

    try:
        species_tree = Tree(conf.species_tree, format=1)
    except Exception:
        try:
            species_tree = Tree(conf.species_tree)
            # todo add check fro Phyloxml
        except Exception:
            logger.error("We have problem with parsing species tree %s using ete3 Tree. Maybe there are some special chars. FastOMA check input failed! Exiting...", conf.species_tree)
            sys.exit(1)

    check_speciestree_internalnode(species_tree)
    if not check_speciestree_leaves(species_tree, species_names):
        logger.error("Halting FastOMA because of invalid species tree")
        sys.exit(1)
    add_internal_node_prune(species_tree, species_names, conf.out_tree)

    species_names = sorted(species_names)
    if not check_proteome(species_names, conf.proteomes):
        logger.error("Halting FastOMA because of invalid proteome input data. FastOMA check input failed! Exiting...")
        sys.exit(1)

    if conf.denovo:
        if find_clusterer(conf.clusterer) is None:
            logger.error("De-novo clustering (--denovo) with --clusterer %s needs %s, which is not on the PATH.",
                         conf.clusterer, conf.clusterer.split("-")[0])
            logger.error("Check input failed. FastOMA halted!")
            sys.exit(1)
        logger.info("De-novo clustering with %s, OMAmer db and hogmaps are not used.", conf.clusterer)
    else:
        # the proteins without OMAmer placement and the singletons are clustered too. Without the default
        # mmseqs this step is skipped with a warning (as before); a clusterer chosen explicitly must exist.
        if conf.clusterer != DEFAULT_CLUSTERER and find_clusterer(conf.clusterer) is None:
            logger.error("--clusterer %s needs %s, which is not on the PATH.",
                         conf.clusterer, conf.clusterer.split("-")[0])
            logger.error("Check input failed. FastOMA halted!")
            sys.exit(1)
        hogmap_files = conf.hogmap is not None and os.path.exists(conf.hogmap)
        species_hogmaps = []
        if hogmap_files:
            species_hogmaps = check_hogmap_files(conf.hogmap)

        hogmap_complete = False
        if set(species_hogmaps) == set(species_names):
            hogmap_complete = True

        omamerdb = check_omamer_db(conf.omamer_db)

        if not(omamerdb or hogmap_complete):
            logger.error("OMAmer db does not exist and no hogmap provided.")
            logger.error("Check input failed. FastOMA halted!")
            sys.exit(1)
        else:
            logger.info("OMAmer db or hogmap exist. It looks ok.")

    # todo  check splice file format . if the name matches with the proteome files.
    splice_files = conf.splice is not None and os.path.exists(conf.splice)
    if splice_files:
        logger.debug("splice folder exist. Let's see its inside.")
        isoform_by_gene_all = _utils_roothog.parse_isoform_files(species_names, conf.splice)
        check_splice(isoform_by_gene_all)
    else:
        logger.info("Splice folder doesn't exist and that's ok.")
    logger.info("Input check finished successfully (since no error is found)! ")

