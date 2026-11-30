from .mmseqs import cluster_sequences, find_mmseqs
from .diamond import cluster_sequences_diamond, find_diamond

# --clusterer choices of fastoma-infer-roothogs / fastoma-check-input
CLUSTERERS = ("mmseqs", "diamond-cluster", "diamond-deepclust")


def find_clusterer(clusterer):
    """the path of a working binary for `clusterer` (one of CLUSTERERS), or None."""
    if clusterer == "mmseqs":
        return find_mmseqs()
    if clusterer.startswith("diamond-"):
        return find_diamond()
    raise ValueError(f"unknown clusterer {clusterer!r}, expected one of {CLUSTERERS}")
