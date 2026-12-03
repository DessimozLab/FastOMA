"""Clustering of protein sequences with DIAMOND (``diamond cluster`` / ``diamond deepclust``).

    clusters = cluster_sequences_diamond(records, workflow="deepclust", threads=4, memory_limit="6G", coverage=0.8)

``cluster`` and ``deepclust`` are the same all-vs-all clustering; they differ only in the default
identity cutoff (``--approx-id`` 50% for cluster, 0% for deepclust, meant for distant homologs).
min_seq_id is passed as ``--id``, the identity of the alignment like mmseqs --min-seq-id, which
replaces that cutoff; it needs diamond >= 2.2.1.
Like mmseqs, the records are passed under their index and the clusters are mapped back to them.
The options have the same names and units as those of the mmseqs wrapper and are translated here.
"""
import logging
import os
import shutil
import tempfile

from .. import WrapperError
from ._common import check_cov_mode, find_executable, format_options, read_clusters, run, write_indexed_fasta

logger = logging.getLogger(__name__)

DEFAULT_EXECUTABLE = "diamond"
WORKFLOWS = ("cluster", "deepclust")
DIAMOND_DEFAULT_COVER = 80   # % (--member-cover default), used for cov_mode="bidirectional" without coverage


def find_diamond(executable=DEFAULT_EXECUTABLE):
    """the path of a working diamond binary, or None."""
    return find_executable(executable, ["version"])


def cluster_sequences_diamond(records, workflow="cluster", executable=DEFAULT_EXECUTABLE, threads=None,
                              memory_limit=None, coverage=None, cov_mode=None, min_seq_id=None, tmp_dir=None):
    """cluster the sequences of `records` (Bio.SeqRecord) with ``diamond <workflow>``.

    Returns the clusters as lists of records, in the order diamond reports them, each starting with
    its representative; singletons included. Options left at None are not passed, so diamond uses
    its defaults (threads: all cores; coverage 0.8 of the member; min_seq_id 0.5 for cluster, 0 for
    deepclust). coverage and min_seq_id are fractions (0-1) as for mmseqs and passed in percent;
    cov_mode "member" is --member-cover, "bidirectional" is --mutual-cover. min_seq_id is --id,
    the identity of the alignment, which replaces the default --approx-id cutoff of the workflow.
    memory_limit (e.g. "6000M", diamond -M) is not a hard limit, but diamond otherwise sizes its
    blocks for a large machine. The temporary files go to a new folder in `tmp_dir` (default: the
    current directory) and are removed afterwards.

    Raises WrapperError if diamond fails, with its exit code (128 + signal number if killed)."""
    if workflow not in WORKFLOWS:
        raise ValueError(f"unknown diamond clustering workflow {workflow!r}, expected one of {WORKFLOWS}")
    check_cov_mode(cov_mode)
    records = list(records)
    if not records:
        return []
    path = shutil.which(executable)
    if path is None:
        raise WrapperError(f"{executable} not found on the PATH")
    cover = None if coverage is None else _percent(coverage)
    if cov_mode == "bidirectional":
        cover_opts = {"--mutual-cover": DIAMOND_DEFAULT_COVER if cover is None else cover}
    else:
        cover_opts = {"--member-cover": cover}
    with tempfile.TemporaryDirectory(prefix="diamond_", dir=tmp_dir or os.getcwd()) as work:
        fasta = os.path.join(work, "input.fa")
        write_indexed_fasta(records, fasta)
        out = os.path.join(work, "clusters.tsv")
        tmp = os.path.join(work, "tmp")
        os.mkdir(tmp)
        options = {"--threads": threads, "--id": None if min_seq_id is None else _percent(min_seq_id),
                   **cover_opts, "-M": memory_limit, "--tmpdir": tmp}
        cmd = [path, workflow, "-d", fasta, "-o", out] + format_options(options)
        run(cmd, f"diamond {workflow}")
        return read_clusters(out, records)


def _percent(fraction):
    """a fraction (0-1) in percent, without a trailing .0 for whole numbers."""
    value = round(fraction * 100, 6)
    return int(value) if value == int(value) else value
