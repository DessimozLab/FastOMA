import contextlib
import functools
import math
import os
import subprocess
import logging
import threading

from ete3 import Tree

from .zoo.wrappers.aligners import mafft
from .zoo.wrappers.treebuilders import fasttree
from .zoo.wrappers.trimmers.trimal import TrimAl

logger = logging.getLogger(__name__)

seed_random = 1234  # Also in _hog_class.py
tree_tool = "fasttree"   #  "fasttree"  "iqtree"   # todo iqtree is very slow and not tested properly
rooting_mad_executable_path = "mad"  # it could be also a full address ends with mad like  /user/myfolder/mad

# upper bound of threads a single external tool call may use; both scale poorly beyond that
mafft_max_threads = 8
fasttree_max_threads = 4


def _cgroup_cpu_quota():
    """cpu limit of the cgroup this process runs in (docker --cpus, kubernetes limits), or None.
    Supports cgroup v2 (cpu.max) and v1 (cpu.cfs_quota_us / cpu.cfs_period_us)."""
    try:
        with open("/sys/fs/cgroup/cpu.max") as fh:
            quota, period = fh.read().split()[:2]
        if quota != "max":
            return max(1, math.ceil(int(quota) / int(period)))
        return None
    except (OSError, ValueError):
        pass
    try:
        with open("/sys/fs/cgroup/cpu/cpu.cfs_quota_us") as fh:
            quota = int(fh.read())
        with open("/sys/fs/cgroup/cpu/cpu.cfs_period_us") as fh:
            period = int(fh.read())
        if quota > 0 and period > 0:
            return max(1, math.ceil(quota / period))
    except (OSError, ValueError):
        pass
    return None


def available_cpus():
    """number of cpus this process may run on. Unlike os.cpu_count(), this respects
    the cpu affinity mask set by e.g. slurm or taskset (where the platform supports it)
    and the cpu quota of the cgroup (e.g. docker --cpus or kubernetes cpu limits)."""
    try:
        cpus = len(os.sched_getaffinity(0))
    except AttributeError:
        cpus = os.cpu_count() or 1
    quota = _cgroup_cpu_quota()
    if quota is not None:
        cpus = min(cpus, quota)
    return max(1, cpus)


class ThreadBudget:
    """
    Shares a fixed number of cpu threads between the concurrently inferred taxonomic levels
    and the external tools (mafft, FastTree) they run.

    A tool call blocks until at least one thread is free, then takes up to a fair share of
    the free threads: total divided by the number of levels currently being inferred, capped
    at max_threads. Near the leaves many levels run concurrently and each tool call gets a
    single thread; near the root few levels remain and their large alignments / trees get
    the threads that are left. Threads are given back as soon as the tool call returns.
    """
    def __init__(self, total=1):
        self._cond = threading.Condition()
        self._total = 1
        self._free = 1
        self._active_workers = 0
        self.set_total(total)

    @property
    def total(self):
        return self._total

    def set_total(self, total):
        total = int(total)
        if total < 1:
            raise ValueError(f"thread budget must be at least 1, got {total}")
        with self._cond:
            if self._free != self._total:
                raise RuntimeError("cannot change the thread budget while threads are in use")
            self._total = self._free = total
            self._cond.notify_all()

    @contextlib.contextmanager
    def worker(self):
        """marks the enclosed code as one concurrently running level inference."""
        with self._cond:
            self._active_workers += 1
        try:
            yield
        finally:
            with self._cond:
                self._active_workers -= 1

    @contextlib.contextmanager
    def threads(self, max_threads=None):
        """reserves between 1 and max_threads threads, yields the number reserved."""
        with self._cond:
            self._cond.wait_for(lambda: self._free > 0)
            share = max(1, self._total // max(1, self._active_workers))
            cap = self._total if max_threads is None else max(1, max_threads)
            n = min(self._free, share, cap)
            self._free -= n
        try:
            yield n
        finally:
            with self._cond:
                self._free += n
                self._cond.notify_all()


thread_budget = ThreadBudget(1)


def set_thread_budget(nr_threads):
    thread_budget.set_total(nr_threads)


def merge_msa(list_msas):
    """
    merge orthoxml_to_newick.py list of MSAs (multiple sequnce aligmnet)
    by run mafft on them.
    Each element of msa should be orthoxml_to_newick.py MultipleSeqAlignment object.

    output: merged (msa)
    """
    logger.debug("Number of items in list_msas " + str(len(list_msas)))
    logger.debug(str(list_msas[:4]) + "...")
    logger.debug("max length is " + str(max([len(i[0]) for i in list_msas])) + " .")

    #logger.debug("we are mergin subhogs"+len(list_msas))
    # logger.debug(str(list_msas[0][0].id ) + "\n")
    # SeqIO.write(list_msas ?? , genetree_msa_file_addr + ".unaligned.fa", "fasta")

    # todo using more cpus ?  (now a bit better using --thread -1)
    # sometimes better not to merge and remove gapps and do from scratch!
    wrapper_mafft_merge = mafft.Mafft(list_msas, datatype="PROTEIN")
    # todo add merge
    # if len(list_msas) < _config.num_msas_merge_mafft:
    #     wrapper_mafft_merge.options['--merge'].active = True
    # else:
    #     wrapper_mafft_merge.options['--merge'].active = False
    
    #mafft --auto Automatically selects an appropriate strategy from L-INS-i, FFT-NS-i and FFT-NS-2, according to data size. Default: off (always FFT-NS-2)
    wrapper_mafft_merge.options['--auto'].set_value(False) # todo we can make it as an argument in fastoma-infer-subhogs. 
    # wrapper_mafft_merge.options['--anysymbol'].active = True
    wrapper_mafft_merge.options['--anysymbol'].set_value(True)
    # --randomseed
    wrapper_mafft_merge.options['--randomseed'].set_value(seed_random)
    # never --thread -1: mafft would then count the physical cores of the machine and ignore
    # the cpus actually allocated to this job (e.g. by slurm)
    with thread_budget.threads(mafft_max_threads) as nr_threads:
        wrapper_mafft_merge.options['--thread'].set_value(nr_threads)
        merged = wrapper_mafft_merge()
    logger.debug("running mafft with %d threads took %s", nr_threads, wrapper_mafft_merge.elapsed_time)
    return merged


@functools.lru_cache(maxsize=None)
def _fasttree_uses_openmp(executable):
    """whether this FastTree binary is an OpenMP build. Only those use more than one thread
    (the OpenMP build is often installed as FastTreeMP; plain FastTree is usually single-threaded).
    Its usage header then reads e.g. 'FastTree 2.1.11 Double precision (No SSE3), OpenMP (4 threads)'."""
    try:
        res = subprocess.run([executable, "-expert"], stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                             env=dict(os.environ, OMP_NUM_THREADS="1"), timeout=30)
    except (OSError, subprocess.SubprocessError):
        return False
    header = res.stdout.decode(errors="replace").splitlines()[:3]
    return any("OpenMP" in line for line in header)


def infer_gene_tree(msa):
    """
    infere gene tree using fastTree for the input msa
    and write it as orthoxml_to_newick.py file

    output: gene tree in nwk format
    """
    # prot_ids = [i.id for i in msa]
    # assert len(set(prot_ids)) == len(prot_ids), "non uniq fasta record in msa "+str(prot_ids)
    # since quote is activated, the description of prots will be in the gene tree leaves. so we need to remove that.
    msa_edited = []
    for rec in msa:
        rec.description = ""
        msa_edited.append(rec)
    if tree_tool == "fasttree":
        wrapper_tree = fasttree.Fasttree(msa_edited, datatype="PROTEIN")
        wrapper_tree.options.options['-fastest'].active = True  # speed up the neighbor joining phase in fasttree & reduce memory usage  (recommended for >50,000 sequences)
        #  we don't really need fastest for small dataset and making this False didn't make qfo result better
        wrapper_tree.options.options['-quote'].active = True   # .set_value(True)  doesnt work.
        wrapper_tree.options.options['-seed'].set_value(seed_random)
        #wrapper_tree.options.options['-nt'].active = True
        # todo using more cpus ?
        # elif _config.tree_tool == "iqtree": # very slow not recommanded
        #     wrapper_tree = iqtree.Iqtree(msa, datatype="PROTEIN")
        #     wrapper_tree.options.options['-m'].set_value("LG+I+G")
        #     wrapper_tree.options.options['-nt'].set_value(1)

    # FastTree builds with OpenMP use all cores of the machine unless OMP_NUM_THREADS is set
    # threads are only worth reserving if the binary can use them
    max_threads = fasttree_max_threads if _fasttree_uses_openmp(wrapper_tree.cli.exe) else 1
    with thread_budget.threads(max_threads) as nr_threads:
        wrapper_tree.cli.env = dict(os.environ, OMP_NUM_THREADS=str(nr_threads))
        result_tree1 = wrapper_tree()
    if wrapper_tree.stderr:
        logger.debug("tree inference stderr " + str(wrapper_tree.stderr))
    time_taken_tree = wrapper_tree.elapsed_time
    result_tree2 = wrapper_tree.result
    tree_nwk = result_tree2["tree"].as_string(schema='newick') #str(result_tree2["tree"])
    return tree_nwk

def trim_msa(msa):
    try:
        trimal = TrimAl(msa)
        trimal.options['-automated1'].set_value(True)
        msa_out = trimal()

    except:
        # when the input msa is too much gappy
        # output trimmed msa is empty and trimal do not generate output file and raise FileNotFoundError  and  WrapperError
        # return AlignIO.read(output, 'fasta')
        msa_out = []

    return msa_out


def mad_rooting(input_tree_file_path: str):  # , mad_executable_path: str = "./mad"
    """
    Rooting a tree using MAD algorithm.
    :param input_tree_file_path: path to the input tree file.
    :param mad_excutable_path: path to the MAD executable.
    :return: rooted tree as PhyloTree object.

    https://www.mikrobio.uni-kiel.de/de/ag-dagan/ressourcen/mad2-2.zip
        # Example usage:

    input_tree_file_path = "input_tree.nwk"
    "./mad"

    # Root the tree using MAD.
    rooted_tree = mad_rooting(input_tree_file_path, mad_executable_path)

    """
    # Create the command to run MAD.
    mad_command = f"{rooting_mad_executable_path} -i {input_tree_file_path}"
    # Run MAD and ignore the output.
    #os.system(mad_command)


    logger.debug("MAD rooting started")
    #bashCommand = f"mad {gene_tree_address}"
    process = subprocess.Popen(mad_command.split(), stdout=subprocess.PIPE)
    output, error = process.communicate()

    if "Error analyzing file" in str(output) or error:
        raise RuntimeError("Error running MAD rooting: \n{}\n{}".format(output, error))

    elif "rooted trees written" in str(output): # 3 rooted trees written to tree_664187_Eukaryota.nwk.rooted Warning: Trees with repeating branch lengths are suspicious (3 repeating values).
        with open(input_tree_file_path + ".rooted", 'rt') as f_in:
            trees = []
            for line_tree1 in f_in:
                if line_tree1.strip():
                    trees.append(line_tree1.strip())
        # todo which one to choose ?
        rooted_tree = Tree(trees[0])
    else:  # Rooted tree written to 'tree_672375_Theria.nwk.rooted'
        rooted_tree = Tree(input_tree_file_path + ".rooted")
    logger.debug("MAD rooting finished")
    return rooted_tree
