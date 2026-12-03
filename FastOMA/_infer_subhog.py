import collections
import csv
import itertools
import sys
from pathlib import Path
import gzip

import dendropy
from Bio import SeqIO
from Bio.Align import MultipleSeqAlignment
import concurrent.futures
import time
import os
import shutil
import pickle
import gc
import random

from Bio.SeqRecord import SeqRecord
from ete3 import Tree, TreeNode
import xml.etree.ElementTree as ET
from typing import List

# import networkx as nx
# import matplotlib.pyplot as plt
from . import _wrappers, logger
from . import _utils_subhog
from . import _utils_frag_SO_detection
from . import _protein_trace as ptrace
from ._invariants import invariant_violated as _invariant_violated
from ._hog_class import HOG, Representative, split_hog, root_orthoxml, ScoreFlags
from ._utils_subhog import MSAFilter, MSAFilterElbow, MSAFilterTrimAL

from .zoo.utils import unique
from .zoo.wrappers import WrapperError

low_so_detection = True # detection of proteins with low species overlap score in gene tree
fragment_detection = True  # this also need to be consistent in _hog_class.py
keep_subhog_each_pickle = False
inferhog_resume_subhog = True
inferhog_min_hog_size_xml = 2     # by setting this as 1, pyham won't work on xml output.


def read_infer_xml_rhogs_batch(rhogid_batch_list, inferhog_concurrent_on, pickles_rhog_folder, pickles_subhog_folder_all, rhogs_fa_folder, conf_infer_subhhogs):
    """
    infer subHOGs for a list of rootHOGs
    """
    logger.debug("Inferring subHOGs for batch of %d rootHOGs started.", len(rhogid_batch_list))
    hogs_rhog_xml_len_batch = []
    for rhogid in rhogid_batch_list:
        hogs_rhogs_xml_len = read_infer_xml_rhog(rhogid, inferhog_concurrent_on, pickles_rhog_folder,  pickles_subhog_folder_all, rhogs_fa_folder, conf_infer_subhhogs)
        hogs_rhog_xml_len_batch.append(hogs_rhogs_xml_len)

    return hogs_rhog_xml_len_batch


def read_infer_xml_rhog(rhogid, inferhog_concurrent_on, pickles_rhog_folder,  pickles_subhog_folder_all, rhogs_fa_folder, conf_infer_subhhogs):
    """
    infer subHOGs for a  rootHOGs
    """

    pickles_subhog_folder = pickles_subhog_folder_all + "/rhog_" + rhogid + "/"
    if not os.path.exists(pickles_subhog_folder):
        os.makedirs(pickles_subhog_folder)

    # if (_config.gene_trees_write or _config.msa_write) and not os.path.exists("./genetrees"):
    #     os.makedirs("./genetrees")

    logger.info("\n" + "==" * 10 + "\n Start working on root hog: " + rhogid + ". \n")
    rhog_i_prot_address = os.path.join(rhogs_fa_folder, f"HOG_{rhogid}.fa")
    rhog_i = list(SeqIO.parse(rhog_i_prot_address, "fasta"))
    logger.info("number of proteins in the rHOG is %d.", len(rhog_i))
    # the file "species_tree_checked.nwk" is created by the check_input.py
    (species_tree) = _utils_subhog.read_species_tree(conf_infer_subhhogs.species_tree)

    (species_tree, species_names_rhog, prot_names_rhog, full_species_tree) = _utils_subhog.prepare_species_tree(rhog_i, species_tree, rhogid)
    species_names_rhog = list(set(species_names_rhog))
    logger.info("Number of unique species in rHOG " + rhogid + " is " + str(len(species_names_rhog)) + ".")

    try:
        if inferhog_concurrent_on:  # for big HOG we use parallelization at the level taxonomic level using concurrent
            infer_hogs_concurrent(species_tree, rhogid, pickles_subhog_folder_all, rhogs_fa_folder, conf_infer_subhhogs)
        else:
            infer_hogs_for_rhog_levels_recursively(species_tree, rhogid, pickles_subhog_folder_all, rhogs_fa_folder, conf_infer_subhhogs)
    except WrapperError as e:
        logger.exception("Error of external tool during subhog inference: %s", str(e))
        sys.exit(getattr(e, "exit_code", 1))


    #####  Now read the final pickle file for this rootHOG
    root_node_name = species_tree.name
    pickle_subhog_file = pickles_subhog_folder + str(root_node_name) + ".pickle"
    with open(pickle_subhog_file, 'rb') as handle:
        hogs_a_rhog = pickle.load(handle)

    if not keep_subhog_each_pickle:
        shutil.rmtree(pickles_subhog_folder)

    score_flags = ScoreFlags(
        store_completeness_score=conf_infer_subhhogs.store_completeness_score,
        store_implied_losses_score=conf_infer_subhhogs.store_implied_losses_score,
        store_tcs_score=conf_infer_subhhogs.store_tcs_score,
    )

    tot_genes, placed_genes = 0, 0
    hogs_rhogs_xml = []
    members_final = set()
    for hog_i in hogs_a_rhog:
        tot_genes += len(hog_i)
        groups = root_orthoxml(hog_i, full_species_tree, score_flags) if len(hog_i) >= inferhog_min_hog_size_xml else []
        written = {g.get("id") for group in groups for g in group.iter("geneRef")}
        # a member is written unless it ends up alone: a singleton HOG, or a single-gene copy of a
        # duplication older than the species tree root (see root_orthoxml)
        in_xml = {member: all(part.split("||")[2].strip() in written for part in member.split("_|_"))
                  for member in hog_i.get_members()}
        placed_genes += sum(in_xml.values())
        if ptrace.is_enabled():
            members_final |= {part for m in hog_i.get_members() for part in m.split("_|_")}  # merged fragments count per protein
            for member, is_written in in_xml.items():
                final_event = "in_final_hog" if is_written else "final_singleton_not_written"
                ptrace.member_event(member, "infer_subhogs", final_event, rhogid, f"hog={hog_i.hogid} size={len(hog_i)}")
        if groups:
            hogs_rhogs_xml.extend(groups)
            if conf_infer_subhhogs.v > 1:
                logger.debug("writing an orthoxml stub file for hog %s", hog_i.hogid)
                for group in groups:
                    with open(f'orthostub_{rhogid}_xml_{group.get("id")}.xml', 'wb') as handle:
                        ET.indent(group, space='  ', level=0)
                        oxml_et = ET.ElementTree(group)
                        oxml_et.write(handle, encoding="utf-8")
        elif len(hog_i) >= inferhog_min_hog_size_xml:
            logger.debug("not reporting %s: a duplication older than the species tree root into single genes", hog_i)
        else:
            logger.debug("we are not reporting due to fastoma singleton hog |*|  " + str(list(hog_i._members)[0]))

    # any protein of the input rootHOG that is in no final HOG and was not reported as lost above
    if ptrace.is_enabled():
        for rec in rhog_i:
            if rec.id not in members_final:
                ptrace.member_event(rec.id, "infer_subhogs", "missing_at_end", rhogid)

    pickles_rhog_file = pickles_rhog_folder + '/file_' + rhogid + '.pickle'
    with open(pickles_rhog_file, 'wb') as handle:
        # dill_pickle.dump(hogs_rhogs_xml, handle, protocol=dill_pickle.HIGHEST_PROTOCOL)
        pickle.dump(hogs_rhogs_xml, handle, protocol=pickle.HIGHEST_PROTOCOL)
    logger.info("All subHOGs for the rootHOG %s as OrthoXML format is written in %s", rhogid, pickles_rhog_file)
    logger.info(" --> placed %d out of %d proteins (%.2f%%). %d proteins in original roothog",
                placed_genes, tot_genes, 100*placed_genes/tot_genes, len(rhog_i))
    hogs_rhogs_xml_len = len(hogs_rhogs_xml)

    # let's also dump an orthoxml file with the hogs from this rootHOG for debugging purposes
    if conf_infer_subhhogs.v > 1:
        oxml = build_xml_from_rhog(rhogid, rhog_i, hogs_rhogs_xml)
        with open(f"ortho_{rhogid}.orthoxml", 'wb') as handle:
            oxml.write(handle, encoding="utf-8", xml_declaration=True)
    # to see orthoxml as string, you might need to do it for different idx
    # idx=0; from xml.dom import minidom; import xml.etree.ElementTree as ET; minidom.parseString(ET.tostring(hogs_rhogs_xml[idx])).toprettyxml(indent="   ")
    del hogs_a_rhog  # to be memory efficient
    gc.collect()
    return hogs_rhogs_xml_len


def build_xml_from_rhog(rhogid:str, seqs:List[SeqRecord], hogs:List[ET.Element]) -> ET.ElementTree:
    seqs.sort(key=lambda rec: rec.id.split('||')[1])  # sort by species name
    root = ET.Element('orthoXML', attrib={"xmlns": "http://orthoXML.org/2011/", "origin": "FastOMA-infer-subhogs"})
    ET.SubElement(root, "notes").text = f"HOGs inferred during infer-subhog step from RootHOG {rhogid}."
    for sp, recs in itertools.groupby(seqs, lambda rec: rec.id.split('||')[1]):
        sp_elem = ET.SubElement(root, 'species', attrib={"name": sp, "NCBITaxId": "0"})
        db_elem = ET.SubElement(sp_elem, 'database', attrib={"name": sp, "version": "0"})
        genes = ET.SubElement(db_elem, 'genes')
        for rec in recs:
            ref, _, id_ = rec.id.split('||')
            ET.SubElement(genes, 'gene', attrib={"id": id_, "protId": ref})
    scores = ET.SubElement(root, "scores")
    ET.SubElement(scores, "scoreDef",
                  {"id": "CompletenessScore","desc": "Fraction of expected species with genes in the (Sub)HOG"})
    ET.SubElement(scores, "scoreDef",
                  {"id": "TCSScore", "desc": "Taxonomic Congruence Score: how well the (Sub)HOG structure matches the species tree topology"})
    ET.SubElement(scores, "scoreDef",
                  {"id": "ImpliedLosses", "desc": "Number of implied gene loss events (Dollo parsimony) within the (Sub)HOG's taxonomic range"})
    groups = ET.SubElement(root, 'groups')
    for hog in hogs:
        groups.append(hog)
    ET.indent(root, space='  ', level=0)
    return ET.ElementTree(root)


def _as_budget_worker(func, *args):
    with _wrappers.thread_budget.worker():
        return func(*args)


def infer_hogs_concurrent(species_tree, rhogid, pickles_subhog_folder_all, rhogs_fa_folder, conf_infer_subhhogs):
    """
    infer subHOGs for a rootHOG using multi-threading (in parallel) on different taxanomic levels of species tree
    """

    pending_futures = {}
    # one worker per thread of the budget; the external tools started by the workers share the same budget.
    # A level is only submitted once all its children are done (their results are pickled to disk), so the
    # levels running at the same time hold disjoint sets of genes: their MSAs and gene trees together are
    # bounded by the size of the rootHOG, not by the number of workers.
    with concurrent.futures.ThreadPoolExecutor(max_workers=_wrappers.thread_budget.total) as executor:
        for node in species_tree.traverse(strategy="preorder"):
            node.dependencies_fulfilled = set()  # a set
            # node.infer_submitted = False
            if node.is_leaf():
                # submit the leaf node (extant species) to build HOGs to threadpool. Leaves run no external
                # tool, so they do not count as budget workers and do not shrink the share of the other levels
                future_id = executor.submit(singletone_hog_, node, rhogid, pickles_subhog_folder_all, rhogs_fa_folder)
                pending_futures[future_id] = node.name

        while len(pending_futures) > 0:
            time.sleep(0.01)
            future_id_list = list(pending_futures.keys())
            futures_to_remove = []
            for future_id in future_id_list:
                if future_id.done():  # done means finished, but may be unsuccessful.
                    species_node_name = pending_futures[future_id]
                    logger.debug("subhog inference for node %s is done", species_node_name)
                    try:
                        future_id.result()
                    except (concurrent.futures.CancelledError, concurrent.futures.TimeoutError) as e:
                        logger.error("subhog inference for node %s is terminated (%s)", species_node_name, str(e))
                        # don't let the queued levels run before the error propagates
                        executor.shutdown(wait=False, cancel_futures=True)
                        raise
                    except Exception as e:
                        logger.exception("subhog inference for node %s failed with %s", species_node_name, str(e))
                        executor.shutdown(wait=False, cancel_futures=True)
                        raise

                    # store future_id for later removal (thread-safe) from pending_futures
                    futures_to_remove.append(future_id)
                    species_node = species_tree.search_nodes(name=species_node_name)[0]
                    if species_node == species_tree:  # we reach the root
                        assert species_node.name == species_tree.name
                        assert len(pending_futures) == len(futures_to_remove)
                        break
                    parent_node = species_node.up
                    parent_node.dependencies_fulfilled.add(species_node_name)  # a set
                    childrend_parent_nodes = set(node.name for node in parent_node.get_children())
                    if parent_node.dependencies_fulfilled == childrend_parent_nodes:
                        future_id_parent = executor.submit(_as_budget_worker, infer_hogs_this_level, parent_node, rhogid, pickles_subhog_folder_all, conf_infer_subhhogs)
                        pending_futures[future_id_parent] = parent_node.name

            # Safely delete futures after iteration
            for future_id in futures_to_remove:
                del pending_futures[future_id]


def infer_hogs_for_rhog_levels_recursively(sub_species_tree, rhogid, pickles_subhog_folder_all, rhogs_fa_folder, conf_infer_subhhogs):
    """
    infer subHOGs for a rootHOG using recursive function to traverse species tree (different taxanomic levels)
    """

    if sub_species_tree.is_leaf():
        singletone_hog_(sub_species_tree, rhogid, pickles_subhog_folder_all, rhogs_fa_folder)
        return

    children_nodes = sub_species_tree.children
    for node_species_tree_child in children_nodes:
        infer_hogs_for_rhog_levels_recursively(node_species_tree_child, rhogid, pickles_subhog_folder_all, rhogs_fa_folder, conf_infer_subhhogs)
    infer_hogs_this_level(sub_species_tree, rhogid, pickles_subhog_folder_all, conf_infer_subhhogs)


def singletone_hog_(node_species_tree, rhogid, pickles_subhog_folder_all, rhogs_fa_folder):
    """
    create subHOGs for leaves of tree (species level). Each protein is a subHOG.
    """

    node_species_name = node_species_tree.name  # there is only one species (for the one protein)
    this_level_node_name = node_species_name
    pickles_subhog_folder = pickles_subhog_folder_all + "/rhog_" + rhogid + "/"
    # logger.debug(" ** inferhog_resume_subhog is " + str(_config.inferhog_resume_subhog))
    if inferhog_resume_subhog:
        # logger.debug("inferhog_resume_subhog is " + str(_config.inferhog_resume_subhog) + " so, we are reading from pickles.")
        pickle_subhog_file = pickles_subhog_folder + str(this_level_node_name) + ".pickle"
        # open already calculated subhogs , but not completed till root in previous run
        if os.path.exists(pickle_subhog_file):
            logger.debug("Level %s loading from pickle file %s", this_level_node_name, pickle_subhog_file)
            try:
                with open(pickle_subhog_file, 'rb') as handle:
                    hogs_this_level_list = pickle.load(handle)
            except (EOFError, IOError) as e:
                logger.warning("pickle file %s seems corrupted or truncated. will redo this level: %s", pickle_subhog_file, this_level_node_name)
                hogs_this_level_list = []
            if len(hogs_this_level_list) > 0:
                logger.debug("Level %s with %d hogs successfully read from pickle", this_level_node_name, len(hogs_this_level_list))
                return len(hogs_this_level_list)

    # logger.debug("reading protien / singletone HOG of  " + str(this_level_node_name))
    hogs_this_level_list = []
    rhog_i_prot_address = rhogs_fa_folder +"/HOG_"+rhogid+".fa"
    with open(rhog_i_prot_address, 'rt') as fasta:
        species_seq_generator = (rec for rec in SeqIO.parse(fasta, format="fasta")
                                 if rec.id.split('||')[1] == node_species_name)
        for prot in species_seq_generator:
            hog_leaf = HOG(prot, node_species_tree.name, rhogid)
            hogs_this_level_list.append(hog_leaf)
    pickle_subhog_file = pickles_subhog_folder + str(this_level_node_name)+".pickle"
    with open(pickle_subhog_file, 'wb') as handle:
        pickle.dump(hogs_this_level_list, handle, protocol=pickle.HIGHEST_PROTOCOL)
    logger.debug("HOGs for  " + str(this_level_node_name)+" including "+str(len(hogs_this_level_list))+ " hogs is written in pickle file.")

    return len(hogs_this_level_list)


def read_children_hogs(node_species_tree, rhogid, pickles_subhog_folder_all):
    this_level_node_name = node_species_tree.name
    pickles_subhog_folder = pickles_subhog_folder_all + "/rhog_" + rhogid + "/"
    # pickle_subhog_file = pickles_subhog_folder + str(this_level_node_name) + ".pickle"
    # if _config.inferhog_resume_subhog:  # open already calculated subhogs , but may not be completed in previous run
    #     if os.path.exists(pickle_subhog_file):
    #         if os.path.getsize(pickle_subhog_file) > 3:  # bytes
    #             with open(pickle_subhog_file, 'rb') as handle:
    #                 # i don't even need to open this even
    #                 hogs_children_level_list = pickle.load(handle)
    #                 if hogs_children_level_list:
    #                     return hogs_children_level_list

    children_name = [child.name for child in node_species_tree.children]
    hogs_children_level_list = []
    for child_name in children_name:
        pickle_subhog_file = pickles_subhog_folder + str(child_name) + ".pickle"
        with open(pickle_subhog_file, 'rb') as handle:
            hogs_children_level_list.extend(pickle.load(handle))  # when there is an error somewhere else, probably with paralelization, for big rootHOG, the root reason of the error won't shown up. but you stope here at worst which is late.
            #  todo, check file exist, how to handle if not
    logger.debug("Finding hogs for rhogid: " + rhogid+ ", for taxonomic level:" + str(
        node_species_tree.name) + " for species sub-tree:\n  " + str(node_species_tree.write(format=1, format_root_node=True)) + "\n")
    return hogs_children_level_list


RepLookup = collections.namedtuple("RepLookup", ["hog", "representative"])
class LevelHOGProcessor:
    def __init__(self, node_species_tree:TreeNode, subhogs:List[HOG], rhogid:str, conf):
        self.node_species_tree = node_species_tree
        self._frozen_hogs_before = set([])
        self.subhogs = {}
        for hog in subhogs:
            if hog.active:
                self.subhogs[hog.hogid] = hog
            else:
                self._frozen_hogs_before.add(hog)
        self.rhogid = rhogid
        self.conf = conf
        self._base_msa_tree_filename = "HOG_"+rhogid+"_"+str(node_species_tree.name)
        self._outname_step = 0
        self._removed_rep = set([])
        self._rep_lookup = self._prepare_lookups()
        self._msa_filter = self._instantiate_msa_filter()

    def _instantiate_msa_filter(self):
        if self.conf.msa_filter_method == "col-row-threshold":
            return MSAFilter(self, self.conf)
        elif self.conf.msa_filter_method == "col-elbow-row-threshold":
            return MSAFilterElbow(self, self.conf)
        elif self.conf.msa_filter_method == "trimal":
            return MSAFilterTrimAL(self, self.conf)
        else:
            raise ValueError("Invalid msa_filter_method value")

    def get_name_of_output(self, is_msa=False, is_tree=False):
        if (is_msa and self.conf.msa_write) or (is_tree and self.conf.gene_trees_write):
            self._outname_step += 1
            return f"{self._base_msa_tree_filename}_it{self._outname_step}"
        return None

    def _prepare_lookups(self):
        lookup = {}
        for hog in self.subhogs.values():
            for rep in hog.get_representatives():
                if rep.get_id() not in self._removed_rep:
                    lookup[rep.get_id()] = RepLookup(hog, rep)
        return lookup

    def find_most_divergent_representatives_from_genetree(self, genetree_subtree:TreeNode):
        """this method returns the N most divergent representatives from a rooted tree. within each cluster
        it selects the one representative sequence that corresponds to the the median distance from the root
        among the sequnces in the cluster.

        :param genetree: the rooted tree (with distances) that should be processed
        :return: the N most divergent representatives for that tree. N is taken from self.conf"""
        genetree = copy_tree(genetree_subtree)

        # we remove the non-enabled representatives from the tree
        keep = [n for n in genetree.iter_leaves() if self._rep_lookup[n.name].representative.enabled]
        if len(keep) < len(genetree):
            genetree.prune(keep, preserve_branch_length=True)
        if len(genetree) <= self.conf.number_of_samples_per_hog:
            return [Representative(self._rep_lookup[n.name].representative) for n in genetree.iter_leaves()]

        # first, annotate the distance from the root
        for n in genetree.traverse():
            n.add_feature('dist_from_root', n.dist + (n.up.dist_from_root if n.up is not None and hasattr(n.up, 'dist_from_root') else 0))
        # now, let's get a list of all the internal nodes ordered with the dist_from_root and find which distance
        # results in number_of_samples_per_hog subtrees that are most divergent
        ordered = sorted([n for n in genetree.traverse() if not n.is_leaf()], key=lambda x: x.dist_from_root)
        idx = min(len(ordered), self.conf.number_of_samples_per_hog) - 1  # in case of multi-fucations, len(ordered) can be shorter than number_of_samples_per_hog
        cutoff = ordered[idx].dist_from_root
        sub_clades = [sub for sub in genetree.iter_leaves(
            is_leaf_fn=lambda n: len(n.children) == 0 or n.dist_from_root >= cutoff
        )]
        # now, let's select for each sub_clade the one leave that is close to the median dist_from_root (no outliers)
        representatives = []
        for sub in sub_clades:
            order_by_dist = sorted((n for n in sub.iter_leaves()), key=lambda n: n.dist_from_root)
            median_elem = order_by_dist[len(order_by_dist)//2]
            new_rep = Representative(self._rep_lookup[median_elem.name].representative,
                                     [self._rep_lookup[z.name].representative for z in order_by_dist])
            representatives.append(new_rep)
        return representatives

    def _get_merge_candidates_with_hogids(self, reconciled_genetree:TreeNode):
        for top_speciation_node in reconciled_genetree.iter_leaves(
                is_leaf_fn=lambda n: len(n.children) == 0 or (hasattr(n, 'evoltype') and n.evoltype == "S")
        ):
            hogids_in_subtree = set([])
            for n in top_speciation_node.iter_leaves():
                n.add_feature('hogid', self._rep_lookup[n.name].hog.hogid)
                hogids_in_subtree.add(n.hogid)
            top_speciation_node.add_feature('hogids', hogids_in_subtree)
            yield top_speciation_node

    def write_msa_or_tree_if_necessary(self, elem, fn_suffix="", features=[]):
        is_tree = isinstance(elem, TreeNode)
        is_msa = isinstance(elem, MultipleSeqAlignment)
        fn = self.get_name_of_output(is_tree=is_tree, is_msa=is_msa)
        if fn is not None:
            fn = Path(fn + fn_suffix)
            with open(fn, 'wt') as fout:
                if is_tree:
                    fout.write(elem.write(format=1, features=features, format_root_node=True))
                elif is_msa:
                    SeqIO.write(elem, fout, format="fasta")
            if is_tree:
                fn2 = fn.stem + ".tsv"
                with open(fn2, 'wt') as fout:
                    writer = csv.writer(fout, dialect="excel-tab")
                    writer.writerow(["id", "hogid", "hog_size", "representative_size", "enabled"])
                    for n in elem.iter_leaves():
                        rep_val = self._rep_lookup[n.name]
                        writer.writerow([n.name, rep_val.hog.hogid, len(rep_val.hog.get_members()), len(rep_val.representative.get_subelements()), rep_val.representative.enabled])
                fn3 = fn.stem + "-rep.tsv.gz"
                with gzip.open(fn3, 'wt') as fout:
                    writer = csv.writer(fout, dialect="excel-tab")
                    writer.writerow(["id", "representative"])
                    for n in elem.iter_leaves():
                        rep_val = self._rep_lookup[n.name]
                        for member in rep_val.representative.get_subelements():
                            writer.writerow([n.name, member])

    def align_subhogs(self):
        sub_msas = [hog.get_msa() for hog in self.subhogs.values() if len(hog.get_msa()) > 0]
        logger.debug(f"Merging {len(sub_msas)} MSAs for rhog: {self.rhogid}, level: {self.node_species_tree.name}")
        if len(sub_msas) == 0:
            logger.info(
                f"Issue 1455, merged_msa is empty {self.rhogid}, for taxonomic level: {self.node_species_tree.name}")
            raise ValueError("Issue 1455, merged_msa is empty")
        if len(sub_msas) > 1:
            merged_msa = _wrappers.merge_msa(sub_msas)
            self.write_msa_or_tree_if_necessary(merged_msa, fn_suffix=".fa")

            if fragment_detection:
                prot_dubious_msa_list, seq_dubious_msa_list = _utils_frag_SO_detection.find_prot_dubious_msa(
                    merged_msa, self.conf)
                if len(prot_dubious_msa_list) > 0:
                    logger.info(f"found fragments: {prot_dubious_msa_list} with {seq_dubious_msa_list}")
                    logger.error("Handling of fragments not yet implemented. Ignoring for now")
        else:
            merged_msa = sub_msas[0]   # when only on  child, the rest msa is empty.
        logger.debug(f"All sub-hogs are merged, merged_msa ({len(merged_msa)},{len(merged_msa[0])}) for "
                     f"rhog: {self.rhogid}, taxonomic level: {self.node_species_tree.name}")
        return merged_msa

    def filter_msa(self, msa):
        if self._msa_filter is None:
            self._msa_filter = MSAFilter(self, self.conf)
        filtered_msa, removed_ids = self._msa_filter.filter_msa(msa)
        if len(filtered_msa) == 0:
            # nothing left to build a gene tree from: the level is skipped (see _process), so the
            # subhogs stay active and can still be merged at the next level
            return filtered_msa
        if len(removed_ids) > 0:
            self._remove_representatives(ids=removed_ids)
        return filtered_msa

    def _remove_representatives(self, ids):
        self._removed_rep.update(ids)
        hogids_to_remove = []
        for hog_id, hog in self.subhogs.items():
            for rep in hog.get_representatives():
                if rep.get_id() not in self._removed_rep:
                    break
            else:
                # going here if not a break -> hog disappeared. remove it from current level and freeze it at level below
                hogids_to_remove.append(hog_id)
                hog.active = False
                self._frozen_hogs_before.add(hog)
        for h in hogids_to_remove:
            self.subhogs.pop(h)
        self._rep_lookup = self._prepare_lookups()


    def infer_genetree_from_msa(self, msa):
        genetree_nwk = _wrappers.infer_gene_tree(msa)
        try:
            genetree = Tree(genetree_nwk + ";", format=0, quoted_node_names=True)
        except ValueError:
            logger.error(f"cannot load genetree from {genetree_nwk}")
            raise RuntimeError("cannot load genetree from {}".format(genetree_nwk))
        self.write_msa_or_tree_if_necessary(genetree, fn_suffix=".nwk")
        return genetree

    def infer_rooted_genetree(self, gene_tree: TreeNode):
        if self.conf.gene_rooting_method == "midpoint":
            r_outgroup = gene_tree.get_midpoint_outgroup()
            gene_tree.set_outgroup(r_outgroup)  # print("Midpoint rooting is done for gene tree.")

        elif self.conf.gene_rooting_method == "midpoint-dendropy":
            dt = dendropy.Tree.get_from_string(gene_tree.write(format=1), schema="newick")
            dt.reroot_at_midpoint()
            nw = dt.as_string(schema="newick", suppress_rooting=True)
            gene_tree = Tree(nw, format=1, quoted_node_names=True)

        elif self.conf.gene_rooting_method == "Nevers_rooting":
            logger.info("Nevers_rooting started for " + str(gene_tree.write(format=1, format_root_node=True)))
            species = Tree("species_tree.nwk", format=1)
            gene_tree = _utils_subhog.get_score_all_root(gene_tree, species)
            logger.info("Nevers_rooting finished for " + str(gene_tree.write(format=1, format_root_node=True)))

        elif self.conf.gene_rooting_method == "mad":
            gene_tree = _wrappers.mad_rooting(gene_tree)  # todo check with qouted gene tree

        elif self.conf.gene_rooting_method == "outlier":  # not yet implmented completely, todo need check with new gene tree
            outliers = _utils_subhog.find_outlier_leaves(gene_tree)
            r_outgroup = _utils_subhog.midpoint_rooting_outgroup(gene_tree, leaves_to_exclude=outliers)
            gene_tree.set_outgroup(r_outgroup)
        else:
            logger.warning("rooting method not found !!   * * * * *  *")
            raise ValueError("invalid rooting method: {}".format(self.conf.gene_rooting_method))
        return gene_tree

    def infer_reconciliation(self, genetree:TreeNode, sos_threshold=0.0):
        """Annotate each internal node with a 'evoltype' and 'sos' attribute.

        The evoltype attribute will be either 'S' or 'D' (speciation or duplication),
        and the 'sos' attribute will contain the fraction of species that overlap among the
        subtrees. The parameter sos_threshold specifies the minimum fraction of species that
        must overlap among the subtrees in order to be considered a duplication.

        :param genetree: the rooted tree that should be processed
        :param sos_threshold: the minimum fraction of species that must overlap among the
                              subtrees in order to be considered a duplication.
        """
        logger.info("\n" + genetree.get_ascii(show_internal=True, attributes=['name', 'hogid']))
        cnt_D, cnt_S = 0, 0
        for n in genetree.traverse('postorder'):
            if n.is_leaf():
                n.add_feature('species', self._rep_lookup[n.name].representative.get_species())
                n.add_feature('hogid', self._rep_lookup[n.name].hog.hogid)
            else:
                assert len(n.children) >= 2, f"{n.name} has {len(n.children)} children"
                specs = tuple(c.species for c in n.children)
                for c in n.children:
                    c.del_feature('species')  # cleanup to avoid excessive memory
                sp_inter = set.intersection(*specs)
                sp_union = set.union(*specs)
                sos = len(sp_inter) / len(sp_union)
                n.add_feature('species', sp_union)
                n.add_feature('sos', sos)
                n.add_feature('so_tuple', (len(sp_inter), len(sp_union)))
                n.add_feature('evoltype', 'D' if sos > sos_threshold else 'S')
                if sos > sos_threshold:
                    cnt_D += 1
                    n.name = f"D{cnt_D}_{len(sp_inter)}_{len(sp_union)}"
                else:
                    cnt_S += 1
                    n.name = f"S{cnt_S}"
        genetree.del_feature('species')
        self.write_msa_or_tree_if_necessary(genetree, fn_suffix="_rec.nwk", features=['evoltype', 'sos', 'so_tuple', 'hogid'])

    def _compute_between_and_within_distances(self, genetree, subtrees_node, partitions):
        mrca = genetree.get_common_ancestor(*subtrees_node)
        id2part = {id_: i for i, p in enumerate(partitions) for id_ in p}
        N = len(partitions)
        dists = collections.defaultdict(list)
        for l1, l2 in itertools.combinations(mrca.iter_leaves(), 2):
            i1 = id2part.get(l1.name, N)
            i2 = id2part.get(l2.name, N)
            dists[(i1, i2)].append(mrca.get_distance(l1, l2))

        return dists

    def _resolve_conflicts(self, gene_tree: TreeNode, subtrees_node, partitions) -> bool:
        """resolves cases of conflicting subhog splittings where
        the representatives of a subhog are split among different subtrees
        and have been merged even before the previous level.

        the method returns a boolean value indicating whether a new reconciliation
        is necessary (e.g. in case the tree has been modified and hence the labeling
        of speciation/duplication might have changed).
        """
        updated_subtree_nodes = []
        for n in subtrees_node:
            # previous rounds of _resolve_conflicts might have left disconnected subtree_nodes
            # so we identify the first node which is either a leaf or a bifurcating node.
            while len(n.children) == 1:
                n = n.children[0]
            updated_subtree_nodes.append(n)
        subtrees_node = updated_subtree_nodes
        mrca = gene_tree.get_common_ancestor(*subtrees_node)
        min_support = min(n.support for n in subtrees_node)
        min_branch_to_subtree = min(gene_tree.get_distance(mrca, n) for n in subtrees_node)
        partitions = sorted(partitions, key=lambda x: [-sum(len(self._rep_lookup[r].representative.get_subelements()) for r in x), -len(x),])
        if False and (min_support < 0.7 or min_branch_to_subtree < 0.01):
            # we collapse things, i.e. separate nodes in tree based on hogid
            # we mv all leaves from the non-biggest partitions to the mrca of the biggest partion
            if len(partitions[0]) > 1:
                target_node = gene_tree.get_common_ancestor(partitions[0])
            else:
                target_node = gene_tree.search_nodes(name=partitions[0][0])[0].up
            for small_partition in partitions[1:]:
                for name in small_partition:
                    n = gene_tree.search_nodes(name=name)[0]
                    parent = n.up
                    n = n.detach()
                    target_node.add_child(n)
                    if len(parent.children) == 1 and parent.up is None:
                        parent.children[0].delete(prevent_nondicotomic=True, preserve_branch_length=True)
                    elif len(parent.children) == 1:
                        parent.delete(prevent_nondicotomic=True, preserve_branch_length=True)
                    # deactivate representative for next level
                    self._rep_lookup[n.name].representative.enabled = False
            return True
        else:
            # we remove the bogus representatives, but keep the labeling of the
            # speciation/duplication nodes. that way, the two subhogs will not get merged
            # at this level (since they are in different subtrees).
            stats = [{'len': len(p),
                      'rep_size': sum(len(self._rep_lookup[r].representative.get_subelements()) for r in p),
                     } for p in partitions]
            logger.info(f"Resolving conflict for {self._rep_lookup[partitions[0][0]].hog.hogid} by ignoring representatives {partitions[1:]}")
            logger.debug(f"{len(partitions)} partitions: {stats}")
            for small_partition in partitions[1:]:
                for name in small_partition:
                    n = gene_tree.search_nodes(name=name)[0]
                    n.delete(prevent_nondicotomic=True, preserve_branch_length=True)
            return False

    def merge_subhogs(self, reconciled_genetree:TreeNode, msa:MultipleSeqAlignment):
        while True:
            hogids_in_subtrees = collections.defaultdict(list)
            for n in self._get_merge_candidates_with_hogids(reconciled_genetree):
                for hogid in n.hogids:
                    hogids_in_subtrees[hogid].append(n)
            if any(len(z) > 1 for z in hogids_in_subtrees.values()):
                logger.info("At least one subhog is split. here is the full labeled genetree:\n"
                            + reconciled_genetree.get_ascii(show_internal=True, attributes=['evoltype', 'sos', 'hogids', 'hogid']))
            else:
                break
            redo_reconcilation = False
            for hogid, subtrees in hogids_in_subtrees.items():
                if len(subtrees) > 1:
                    logger.info(f"Representaives of {hogid} are split among {len(subtrees)} candidate subtrees.")
                    split_parts = [list(n.name for n in sub.iter_leaves() if n.hogid == hogid) for sub in subtrees]
                    split_hogs = split_hog(self.subhogs[hogid], self.node_species_tree.name, *split_parts)
                    if split_hogs and len(split_hogs) > 1:
                        # we could split the current hog. Its parts take its place at this level; its subhogs
                        # that no part leads to have no representative in the gene tree, so they are frozen
                        original = self.subhogs.pop(hogid)
                        for h in split_hogs:
                            if h in original._subhogs:
                                h.active = False
                                self._frozen_hogs_before.add(h)
                            else:
                                self.subhogs[h.hogid] = h
                    else:
                        redo_reconcilation |= self._resolve_conflicts(reconciled_genetree, subtrees, split_parts)
            self._rep_lookup = self._prepare_lookups()
            if redo_reconcilation:
                if len(reconciled_genetree.children) == 1:
                    reconciled_genetree.children[0].delete(preserve_branch_length=True)
                self.infer_reconciliation(reconciled_genetree, sos_threshold=self.conf.threshold_dubious_sd)
        new_hogs = []
        processed_nodes = set([])
        for subtrees in hogids_in_subtrees.values():
            for subtree in subtrees:
                if subtree in processed_nodes:
                    continue
                processed_nodes.add(subtree)
                new_repr = self.find_most_divergent_representatives_from_genetree(subtree)
                hog = HOG([self.subhogs[h] for h in subtree.hogids],
                          self.node_species_tree.name,
                          rhogid=self.rhogid,
                          msa=msa,
                          representatives=new_repr,
                          conf_infer_subhhogs=self.conf)
                new_hogs.append(hog)
        return new_hogs

    def process(self) -> List[HOG]:
        """the HOGs of this level; every protein of the input HOGs is in exactly one of them.

        Both is checked: a protein missing from the output HOGs is kept as a frozen singleton (with a
        warning), a protein in several output HOGs is logged as an error. Neither should happen; with
        the environment variable FASTOMA_STRICT_INVARIANTS set (as the tests do), both raise instead."""
        hogs_before = list(self.subhogs.values()) + list(self._frozen_hogs_before)
        members_before = set().union(set(), *(h.get_members() for h in hogs_before))
        new_hogs = self._process()
        members_after = set().union(set(), *(h.get_members() for h in new_hogs))
        lost = members_before - members_after
        if sum(len(h) for h in new_hogs) != len(members_after):
            counts = collections.Counter(m for h in new_hogs for m in h.get_members())
            _invariant_violated(logger.error, f"proteins of {self.rhogid} are in several HOGs at level "
                                f"{self.node_species_tree.name}: {sorted(m for m, n in counts.items() if n > 1)}")
        if lost:
            # keep the proteins as frozen singletons rather than dropping them (issue #113)
            _invariant_violated(logger.warning, f"{len(lost)} proteins of {self.rhogid} would have been lost at "
                                f"level {self.node_species_tree.name}, kept as singletons: {sorted(lost)}")
            for member in sorted(lost):
                if ptrace.is_enabled():
                    ptrace.member_event(member, "infer_subhogs", "kept_as_singleton_at_level", self.rhogid,
                                        f"level={self.node_species_tree.name}")
                leaf = next(_leaf_hog_of(h, member) for h in hogs_before if member in h.get_members())
                leaf.active = False
                new_hogs.append(leaf)
        return new_hogs

    def _process(self) -> List[HOG]:
        """Process the given roothog at the given taxonomic level.

        This method does all the processessing of the subhogs from the
        previous taxonomic levels. It does

        1. Align the subhogs from the previous levels as a new MSA.
        2. Filter the initial MSA (remove gappy columns and rows)
        3. Infer a genetree for the new filtered MSA
        4. Root (mid-point) and reconcile (with species-overlap) the gene tree
        5. Merge the subhogs from the previous levels into new HOGs
        """
        msa = self.align_subhogs()
        filtered_msa = self.filter_msa(msa)
        if len(filtered_msa) == 0:
            return list(self.subhogs.values()) + list(self._frozen_hogs_before)
        gene_tree = self.infer_genetree_from_msa(filtered_msa)
        if len(gene_tree) > 1:
            rooted_gene_tree = self.infer_rooted_genetree(gene_tree)
            # TODO: dealing with fragments is not done yet.
            self.infer_reconciliation(rooted_gene_tree, sos_threshold=self.conf.threshold_dubious_sd)
        else:
            rooted_gene_tree = gene_tree
        new_hogs = self.merge_subhogs(rooted_gene_tree, msa=filtered_msa)
        new_hogs.extend(self._frozen_hogs_before)
        return new_hogs


def _leaf_hog_of(hog: HOG, member: str) -> HOG:
    """the single-protein HOG of `member` at the bottom of `hog`."""
    path = hog.get_subhog_path(member)
    return path[-1] if path else hog


def infer_hogs_this_level(node_species_tree, rhogid, pickles_subhog_folder_all, conf_infer_subhhogs):
    """
    infer subHOGs for a rootHOG at a taxanomic level
    """

    this_level_node_name = node_species_tree.name
    pickles_subhog_folder = pickles_subhog_folder_all + "/rhog_" + rhogid + "/"
    if node_species_tree.is_leaf():
        logger.warning("issue 1235,it seems that there is only on species in this tree, singleton hogs are treated elsewhere "+ rhogid)

    pickle_subhog_file = pickles_subhog_folder + str(this_level_node_name) + ".pickle"

    # TODO arrage resume with nextflow and also for when read single_tone pickles
    if inferhog_resume_subhog:
        if os.path.exists(pickle_subhog_file) and os.path.getsize(pickle_subhog_file) > 3:  # 3 bytes
            with open(pickle_subhog_file, 'rb') as handle:
                # todo : do I really need to read the pickle file
                hogs_this_level_list = pickle.load(handle)  #[object class HOG HOG:4027_sub1,len=1,taxono=PSETE]
                if hogs_this_level_list:
                    logger.debug("Level " + str(this_level_node_name) + " with " + str(len(hogs_this_level_list)) + " hogs is read from pickle.")
                    return len(hogs_this_level_list)
                else:
                    logger.debug(" Issue  1238510: the pickle file for single tone is empty " + str(hogs_this_level_list) + " " + rhogid)

    hogs_children_level_list = read_children_hogs(node_species_tree, rhogid, pickles_subhog_folder_all)

    if len(hogs_children_level_list) == 1:
        hogs_this_level_list = hogs_children_level_list
        with open(pickle_subhog_file, 'wb') as handle:
            pickle.dump(hogs_this_level_list, handle, protocol=pickle.HIGHEST_PROTOCOL)
        return len(hogs_children_level_list)

    level_processor = LevelHOGProcessor(node_species_tree, hogs_children_level_list, rhogid, conf_infer_subhhogs)
    hogs_this_level_list = level_processor.process()

    with open(pickle_subhog_file, 'wb') as handle:
        pickle.dump(hogs_this_level_list, handle, protocol=pickle.HIGHEST_PROTOCOL)
    return len(hogs_this_level_list)


def copy_tree(t:TreeNode):
    """Copy of an ete3 tree via newick: topology, (quoted) leaf names, branch lengths and support
    values. Internal node names and other node features are not copied (newick format 0 writes the
    support value in place of an internal node's name)."""
    return t.__class__(t.write(quoted_node_names=True, format_root_node=True), quoted_node_names=True)


