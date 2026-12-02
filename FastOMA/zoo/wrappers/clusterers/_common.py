"""helpers shared by the clustering wrappers (mmseqs, diamond).

Both tools read only the first word of a FASTA header as id (and mmseqs even shortens UniProt-style
ids), so the records are written under their index and the clusters mapped back to the records.
Both report the clusters as "representative <TAB> member" lines, the representative also listed as
its own member, so one reader serves both.
"""
import logging
import shutil
import subprocess

from .. import WrapperError

logger = logging.getLogger(__name__)

# which sequences the coverage threshold applies to: both, or only the member (the representative
# may be longer, e.g. a fragment clusters with its full-length protein)
COV_MODES = ("bidirectional", "member")


def check_cov_mode(cov_mode):
    if cov_mode is not None and cov_mode not in COV_MODES:
        raise ValueError(f"unknown coverage mode {cov_mode!r}, expected one of {COV_MODES}")


def find_executable(executable, version_args):
    """the path of a working `executable` (`executable *version_args` succeeds), or None."""
    path = shutil.which(executable)
    if path is None:
        return None
    try:
        subprocess.run([path, *version_args], check=True, capture_output=True, text=True)
    except (OSError, subprocess.CalledProcessError) as e:
        logger.error("%s (%s) is not working: %s", executable, path, e)
        return None
    return path


def write_indexed_fasta(records, fasta):
    with open(fasta, "wt") as fh:
        for idx, rec in enumerate(records):
            fh.write(f">{idx}\n{rec.seq}\n")


def format_options(options):
    """command line arguments of {option: value}; options with value None are left out, value True
    is a flag without argument."""
    args = []
    for opt, value in options.items():
        if value is None or value is False:
            continue
        args += [opt] if value is True else [opt, str(value)]
    return args


def run(cmd, tool):
    """run `cmd`; raise WrapperError if it fails. Its exit_code is that of the tool, or 128 + signal
    number if the tool was killed (e.g. out of memory), so the caller can exit with it and Nextflow
    can retry the task with more resources."""
    logger.info("running %s", " ".join(cmd))
    res = subprocess.run(cmd, capture_output=True, text=True)
    if res.returncode != 0:
        if res.returncode < 0:
            termination, exit_code = f"was terminated by signal {-res.returncode}", 128 - res.returncode
        else:
            termination, exit_code = f"exited with code {res.returncode}", res.returncode
        last_line = (res.stderr.strip() or res.stdout.strip()).splitlines()[-1:] or [""]
        logger.error("%s stdout:\n%s\n%s stderr:\n%s", tool, res.stdout[-3000:], tool, res.stderr[-3000:])
        raise WrapperError(f"{tool} {termination}: {last_line[0]}", exit_code=exit_code)
    return res


def read_clusters(cluster_tsv, records):
    """clusters of a "representative <TAB> member" file, with the index ids mapped back to records."""
    # mmseqs lists the representative first in its cluster, diamond lists the lines in member order;
    # put the representative first in both cases
    clusters = {}
    with open(cluster_tsv) as fh:
        for line in fh:
            rep, member = line.split()
            members = clusters.setdefault(rep, [])
            if member == rep:
                members.insert(0, records[int(member)])
            else:
                members.append(records[int(member)])
    return list(clusters.values())
