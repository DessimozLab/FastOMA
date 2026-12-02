import logging

from ._common import COV_MODES
from .mmseqs import cluster_sequences, find_mmseqs
from .diamond import cluster_sequences_diamond, find_diamond

# --clusterer choices of fastoma-infer-roothogs / fastoma-check-input
CLUSTERERS = ("mmseqs", "diamond-cluster", "diamond-deepclust")
DEFAULT_CLUSTERER = "mmseqs"


def find_clusterer(clusterer):
    """the path of a working binary for `clusterer` (one of CLUSTERERS), or None."""
    if clusterer == "mmseqs":
        return find_mmseqs()
    if clusterer.startswith("diamond-"):
        return find_diamond()
    raise ValueError(f"unknown clusterer {clusterer!r}, expected one of {CLUSTERERS}")


def cluster_proteins(records, clusterer, executable=None, sensitivity=None, **options):
    """cluster `records` with `clusterer` (one of CLUSTERERS); `options` are those both wrappers
    share (threads, memory_limit, coverage, cov_mode, min_seq_id, tmp_dir). sensitivity exists only
    for mmseqs; it is ignored, with a warning, for diamond."""
    if clusterer == "mmseqs":
        return cluster_sequences(records, executable=executable or "mmseqs", sensitivity=sensitivity, **options)
    if clusterer.startswith("diamond-"):
        if sensitivity is not None:
            logging.getLogger(__name__).warning("the sensitivity is an mmseqs option, ignored for %s", clusterer)
        return cluster_sequences_diamond(records, workflow=clusterer[len("diamond-"):],
                                         executable=executable or "diamond", **options)
    raise ValueError(f"unknown clusterer {clusterer!r}, expected one of {CLUSTERERS}")
