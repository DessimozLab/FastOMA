"""Clustering of protein sequences with MMseqs2 (``mmseqs easy-cluster``).

    clusters = cluster_sequences(records, threads=4, coverage=0.8, cov_mode="member")

mmseqs reads only the first word of a FASTA header as id, and for UniProt-style ids
(``sp|P12345|NAME``) it even reduces that to the accession. The records are therefore passed to
mmseqs under their index, and the clusters are mapped back to the records, so any record id works.
"""
import logging
import os
import shutil
import tempfile

from .. import WrapperError
from ._common import check_cov_mode, find_executable, format_options, read_clusters, run, write_indexed_fasta

logger = logging.getLogger(__name__)

DEFAULT_EXECUTABLE = "mmseqs"
# --cov-mode of mmseqs; in clustering, the target of an alignment is the member, the query the representative
MMSEQS_COV_MODE = {"bidirectional": 0, "member": 1}


def find_mmseqs(executable=DEFAULT_EXECUTABLE):
    """the path of a working mmseqs binary, or None."""
    return find_executable(executable, ["version"])


def cluster_sequences(records, executable=DEFAULT_EXECUTABLE, threads=None, memory_limit=None, coverage=None,
                      cov_mode=None, min_seq_id=None, sensitivity=None, tmp_dir=None):
    """cluster the sequences of `records` (Bio.SeqRecord) with ``mmseqs easy-cluster``.

    Returns the clusters as lists of records, in the order mmseqs reports them, each starting with
    its representative; singletons included. Options left at None are not passed, so mmseqs uses its
    defaults (threads: all cores; coverage 0.8 of both sequences; min_seq_id 0; sensitivity 4).
    coverage and min_seq_id are fractions (0-1); cov_mode is "bidirectional" (--cov-mode 0) or
    "member" (--cov-mode 1). memory_limit (e.g. "6000M", --split-memory-limit) caps the memory of
    the prefilter: mmseqs otherwise sizes it from the total RAM of the machine, not from the memory a
    cluster job was given. The temporary files go to a new folder in `tmp_dir` (default: the
    current directory, as /tmp is often small on clusters) and are removed afterwards.

    Raises WrapperError if mmseqs fails; its exit_code is that of mmseqs, or 128 + signal number if
    mmseqs was killed (e.g. out of memory), so the caller can exit with it and Nextflow can retry
    the task with more resources."""
    records = list(records)
    if not records:
        return []
    path = shutil.which(executable)
    if path is None:
        raise WrapperError(f"{executable} not found on the PATH")
    check_cov_mode(cov_mode)
    options = {"--threads": threads, "-c": coverage, "-s": sensitivity, "--min-seq-id": min_seq_id,
               "--cov-mode": MMSEQS_COV_MODE.get(cov_mode), "--split-memory-limit": memory_limit}
    with tempfile.TemporaryDirectory(prefix="mmseqs_", dir=tmp_dir or os.getcwd()) as work:
        fasta = os.path.join(work, "input.fa")
        write_indexed_fasta(records, fasta)
        prefix = os.path.join(work, "result")
        cmd = [path, "easy-cluster", fasta, prefix, os.path.join(work, "tmp")] + format_options(options)
        run(cmd, "mmseqs easy-cluster")
        return read_clusters(prefix + "_cluster.tsv", records)
