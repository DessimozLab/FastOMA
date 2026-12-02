import os.path
import sys

from . import _utils_roothog, logger
from .zoo.wrappers import WrapperError
from .zoo.wrappers.clusterers import CLUSTERERS, COV_MODES, DEFAULT_CLUSTERER, cluster_proteins, find_clusterer
from . import _protein_trace
from . import __version__ as fastoma_version
from .logging_setup import setup_logging



"""

fastoma-infer-roothogs --proteomes proteome --hogmap hogmap --out-rhog-folder omamer_rhogs -vv

without OMAmer, e.g. for simulated proteomes, all proteins are clustered de novo with mmseqs:

fastoma-infer-roothogs --proteomes proteome --denovo --out-rhog-folder omamer_rhogs -vv

the same with diamond deepclust instead of mmseqs:

fastoma-infer-roothogs --proteomes proteome --denovo --clusterer diamond-deepclust --out-rhog-folder omamer_rhogs -vv

"""


def fastoma_infer_roothogs():
    import argparse
    parser = argparse.ArgumentParser(description="checking parameters for FastOMA")
    parser.add_argument("--version", action="version", version="FastOMA v"+fastoma_version)
    parser.add_argument("--proteomes", required=True, help="Path to the folder containing the input proteomes")
    parser.add_argument("--splice", help="Path to the folder containing the splice information files")
    parser.add_argument("--hogmap", help="Path to the folder containing the hogmap files")
    parser.add_argument("--out-rhog-folder", required=True, help="Folder where the roothog fasta files are written") #out_rhog_folder
    parser.add_argument('-v', action="count", default=0, help="Increase verbosity to info/debug")
    parser.add_argument('--min-sequence-length', required=False, default=50, type=int,
                        help="minimum sequence length. Shorter sequences will be ignored. (Default=50)")

    parser.add_argument("--mergHOG-ratioMax-thresh", required=False, type=float, default=0.8, help="For merging rootHOGs, threshold of ratioMax ") # mergHOG_ratioMax_thresh
    parser.add_argument("--mergHOG-ratioMin-thresh", required=False, type=float, default=0.9, help="For merging rootHOGs, threshold of ratioMin ") # mergHOG_ratioMin_thresh
    parser.add_argument("--mergHOG-shared-thresh", required=False, type=float, default=10, help="For merging rootHOGs, threshold of number shared proteins ") # mergHOG_shared_thresh
    parser.add_argument("--mergHOG-fscore-thresh", required=False, type=float, default=70, help="For merging rootHOGs, threshold of famlut score shared proteins ") # mergHOG_fscore_thresh
    parser.add_argument("--big-rhog-size", required=False, type=int, default=50*1000, help= "For big rootHOGs, we have different heuristics") # big_rhog_size
    parser.add_argument("--big-fscore-thresh", required=False, type=int, default=95, help="For huge rootHOGs, we have different heuristics, like filtering low family score protiens") # big_fscore_thresh

    parser.add_argument("--denovo", action="store_true",
                        help="infer the rootHOGs by de-novo clustering of all proteins (see --clusterer) instead of "
                             "OMAmer placements (e.g. for simulated data); --hogmap is ignored")
    parser.add_argument("--clusterer", choices=CLUSTERERS, default=DEFAULT_CLUSTERER,
                        help="tool that clusters the unmapped proteins and the singletons (with --denovo: all "
                             "proteins): mmseqs easy-cluster, diamond cluster or diamond deepclust "
                             "(default: mmseqs)")
    clust = parser.add_argument_group(
        "clustering", "options of the clustering; options that are not given keep the defaults of the clusterer, "
                      "which differ: mmseqs covers both sequences, diamond only the member, at least 0.8; "
                      "diamond cluster requires an approximate identity of 0.5 (estimated from the bitscore), "
                      "mmseqs and diamond deepclust none")
    clust.add_argument("--cluster-threads", type=int, help="number of threads (default: all cores)")
    clust.add_argument("--cluster-memory-limit",
                       help="memory limit, e.g. 6000M (mmseqs --split-memory-limit, diamond -M; neither is a hard "
                            "limit; default: sized from the total RAM of the machine)")
    clust.add_argument("--cluster-coverage", type=float,
                       help="minimum fraction (0-1) of the sequence(s) covered by the alignment "
                            "(mmseqs -c, diamond --member-cover/--mutual-cover)")
    clust.add_argument("--cluster-cov-mode", choices=COV_MODES,
                       help="the coverage applies to both sequences (mmseqs --cov-mode 0, diamond --mutual-cover) "
                            "or only the cluster member (mmseqs --cov-mode 1, diamond --member-cover)")
    clust.add_argument("--cluster-min-seq-id", type=float,
                       help="minimum sequence identity (0-1) of the alignment (mmseqs --min-seq-id, diamond --id, which "
                            "replaces the approximate identity cutoff of diamond cluster; needs diamond >= 2.2.1)")
    clust.add_argument("--mmseqs-sensitivity", type=float,
                       help="sensitivity of mmseqs (mmseqs -s, default 4; up to 7.5 finds more distant homologs); "
                            "ignored for diamond")
    parser.add_argument("--protein-trace", action="store_true",
                        help="write protein_events_*.events files, used by fastoma-protein-trace to trace every input protein")

    conf = parser.parse_args()
    setup_logging(conf.v)
    logger.debug("Arguments: %s", conf)
    if conf.protein_trace:
        _protein_trace.enable()

    # Step 1: Parse input data
    logger.info("Parsing proteomes...")
    species_names, prot_recs_lists, fasta_format_keep = _utils_roothog.parse_proteomes(
        conf.proteomes, conf.min_sequence_length
    )
    logger.info("Processing protein records...")
    prot_recs_all = _utils_roothog.add_species_name_prot_id(prot_recs_lists)

    clusterer_path = find_clusterer(conf.clusterer)
    # without the default mmseqs, clustering the unmapped proteins and singletons is skipped (see below);
    # a clusterer chosen explicitly, or needed for --denovo, must exist
    if not clusterer_path and (conf.denovo or conf.clusterer != DEFAULT_CLUSTERER):
        logger.error("%s with --clusterer %s needs %s, which is not on the PATH.",
                     "De-novo clustering (--denovo)" if conf.denovo else "Clustering the unmapped proteins",
                     conf.clusterer, conf.clusterer.split("-")[0])
        sys.exit(1)
    if conf.denovo:
        logger.info("De-novo clustering: all proteins are clustered with %s, no OMAmer placements", conf.clusterer)
        hogmaps, unmapped = _utils_roothog.denovo_unmapped(prot_recs_lists)
    else:
        logger.info("Parsing HOGMAP files...")
        hogmaps, unmapped = _utils_roothog.parse_hogmap_omamer(
            prot_recs_lists, fasta_format_keep, folder=conf.hogmap
        )

    # Step 2: Handle splice isoforms
    isoform_data = None
    if conf.splice is not None and os.path.exists(conf.splice): 
        logger.info("Processing splice variants...")
        isoform_data = _utils_roothog.handle_splice_variants(species_names, hogmaps, conf.splice,
                                                             {sp: {prot_id: len(rec.seq) for prot_id, rec in prots.items()}
                                                              for sp, prots in prot_recs_all.items()})
        _utils_roothog.write_selected_isoforms(isoform_data, prot_recs_lists)
        hogmaps = isoform_data['filtered_hogmaps']
        unmapped = _utils_roothog.filter_unmapped_by_isoforms(unmapped, isoform_data['non_selected'])
    _utils_roothog.check_all_proteins_accounted(prot_recs_all, hogmaps, unmapped, isoform_data)

    # Step 3: Group proteins into root HOGs
    logger.info("Grouping proteins into root HOGs...")
    # rhogs_prots = _utils_roothog.group_prots_roothogs(hogmaps)
    # rhogs_prots = _utils_roothog.handle_singleton(rhogs_prots, hogmaps, conf)
    # rhogs_prots = _utils_roothog.merge_rhogs2(hogmaps, rhogs_prots, conf)
    # rhogs_prots = _utils_roothog.filter_big_roothogs(hogmaps, rhogs_prots, conf)

    rhogs_prots = _utils_roothog.create_root_hogs(hogmaps, conf)


    # Step 4: Save results
    logger.info("Saving results...")
    _utils_roothog.save_gene_id_mapping(prot_recs_all, isoform_data)
    # _utils_roothog.write_root_hogs(rhogs_prots, prot_recs_all, conf.out_rhog_folder)
    
    logger.info(f"Successfully created {len(rhogs_prots)} root HOGs")


    min_rhog_size = 2
    rhogid_written_list = _utils_roothog.write_rhog(rhogs_prots, prot_recs_all, conf.out_rhog_folder, min_rhog_size)
    cnt_unmapped_singleton = 0
    if clusterer_path:
        to_cluster = _utils_roothog.collect_unmapped_singleton(rhogs_prots, unmapped, prot_recs_all,
                                                               unmapped_singleton_fasta="singleton_unmapped.fa")
        cnt_unmapped_singleton = len(to_cluster)
        try:
            clusters = cluster_proteins(to_cluster, conf.clusterer, executable=clusterer_path,
                                        threads=conf.cluster_threads, memory_limit=conf.cluster_memory_limit,
                                        coverage=conf.cluster_coverage, cov_mode=conf.cluster_cov_mode,
                                        min_seq_id=conf.cluster_min_seq_id, sensitivity=conf.mmseqs_sensitivity)
        except WrapperError as e:
            # e.g. killed because it ran out of memory: pass the exit code on, so Nextflow can retry the task
            logger.error("%s", e)
            sys.exit(e.exit_code)
        num_clusters = _utils_roothog.write_clusters(clusters, conf.out_rhog_folder, min_rhog_size,
                                                     source=conf.clusterer)
        logger.info("%d of %d %s clusters written as rootHOGs", num_clusters, len(clusters), conf.clusterer)
    else:
        logger.warning("%s not available, skipping clustering of unmapped and singletons", conf.clusterer)

    # every protein is in exactly one of these (checked above), so the big-rootHOG filter is the rest
    n_input = sum(len(prots) for prots in prot_recs_all.values())
    n_in_rhogs = sum(len(rhogs_prots[rhogid]) for rhogid in rhogid_written_list)
    n_singletons = sum(len(prots) for prots in unmapped.values()) + sum(len(p) == 1 for p in rhogs_prots.values())
    n_isoforms = sum(len(v) for v in _utils_roothog.dropped_isoforms(prot_recs_all, hogmaps, unmapped,
                                                                     isoform_data).values())
    logger.info("%d proteins (after the length filter): %d in %d rootHOGs, %d unmapped or singletons %s, "
                "%d isoforms not selected, %d removed from big rootHOGs", n_input, n_in_rhogs,
                len(rhogid_written_list), n_singletons,
                "sent to clustering" if clusterer_path else f"not clustered (no {conf.clusterer})",
                n_isoforms, n_input - n_in_rhogs - n_singletons - n_isoforms)


if __name__ == "__main__":
    fastoma_infer_roothogs()
