"""Clustering of protein sequences with DIAMOND (``diamond cluster`` / ``diamond deepclust``).

    clusters = cluster_sequences_diamond(records, workflow="deepclust", threads=4, memory_limit="6G")

``cluster`` and ``deepclust`` are the same all-vs-all clustering; they differ only in the default
identity cutoff (``--approx-id`` 50% for cluster, 0% for deepclust, meant for distant homologs).
Like mmseqs, the records are passed under their index and the clusters are mapped back to them.
"""
import logging
import os
import shutil
import tempfile

from .. import WrapperError
from ._common import find_executable, format_options, read_clusters, run, write_indexed_fasta

logger = logging.getLogger(__name__)

DEFAULT_EXECUTABLE = "diamond"
WORKFLOWS = ("cluster", "deepclust")


def find_diamond(executable=DEFAULT_EXECUTABLE):
    """the path of a working diamond binary, or None."""
    return find_executable(executable, ["version"])


def cluster_sequences_diamond(records, workflow="cluster", executable=DEFAULT_EXECUTABLE, threads=None,
                              approx_id=None, member_cover=None, mutual_cover=None, memory_limit=None,
                              tmp_dir=None):
    """cluster the sequences of `records` (Bio.SeqRecord) with ``diamond <workflow>``.

    Returns the clusters as lists of records, in the order diamond reports them, each starting with
    its representative; singletons included. Options left at None are not passed, so diamond uses
    its defaults (threads: all cores; member_cover: 80%). approx_id, member_cover and mutual_cover
    are in percent; mutual_cover overrides member_cover. memory_limit (e.g. "6G", diamond -M) is not
    a hard limit, but diamond otherwise sizes its blocks for a large machine. The temporary files go
    to a new folder in `tmp_dir` (default: the current directory) and are removed afterwards.

    Raises WrapperError if diamond fails, with its exit code (128 + signal number if killed)."""
    if workflow not in WORKFLOWS:
        raise ValueError(f"unknown diamond clustering workflow {workflow!r}, expected one of {WORKFLOWS}")
    records = list(records)
    if not records:
        return []
    path = shutil.which(executable)
    if path is None:
        raise WrapperError(f"{executable} not found on the PATH")
    with tempfile.TemporaryDirectory(prefix="diamond_", dir=tmp_dir or os.getcwd()) as work:
        fasta = os.path.join(work, "input.fa")
        write_indexed_fasta(records, fasta)
        out = os.path.join(work, "clusters.tsv")
        tmp = os.path.join(work, "tmp")
        os.mkdir(tmp)
        options = {"--threads": threads, "--approx-id": approx_id, "--member-cover": member_cover,
                   "--mutual-cover": mutual_cover, "-M": memory_limit, "--tmpdir": tmp}
        cmd = [path, workflow, "-d", fasta, "-o", out] + format_options(options)
        run(cmd, f"diamond {workflow}")
        return read_clusters(out, records)
