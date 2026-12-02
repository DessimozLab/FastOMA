import shutil
import subprocess
import threading
import time
import unittest
from unittest import mock

from Bio.Align import MultipleSeqAlignment
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord

from FastOMA import _wrappers
from FastOMA._wrappers import ThreadBudget
from FastOMA.zoo.wrappers import abstract_cli


class ThreadBudgetTest(unittest.TestCase):
    def test_sequential_call_gets_all_threads_up_to_cap(self):
        budget = ThreadBudget(6)
        with budget.threads() as n:
            self.assertEqual(n, 6)
        with budget.threads(max_threads=4) as n:
            self.assertEqual(n, 4)

    def test_threads_are_returned(self):
        budget = ThreadBudget(3)
        with budget.threads():
            pass
        with budget.threads() as n:
            self.assertEqual(n, 3)

    def test_fair_share_per_active_worker(self):
        budget = ThreadBudget(8)
        with budget.worker(), budget.worker(), budget.worker(), budget.worker():
            with budget.threads() as n:
                self.assertEqual(n, 2)
        with budget.worker(), budget.worker(), budget.worker():
            with budget.threads() as n:
                self.assertEqual(n, 2)  # 8 // 3

    def test_gets_at_least_one_thread_when_workers_exceed_budget(self):
        budget = ThreadBudget(2)
        with budget.worker(), budget.worker(), budget.worker():
            with budget.threads() as n:
                self.assertEqual(n, 1)

    def test_blocks_until_a_thread_is_free(self):
        budget = ThreadBudget(1)
        got = []

        def take():
            with budget.threads() as n:
                got.append(n)

        with budget.threads():
            t = threading.Thread(target=take)
            t.start()
            t.join(0.1)
            self.assertTrue(t.is_alive())
        t.join(1)
        self.assertFalse(t.is_alive())
        self.assertEqual(got, [1])

    def test_never_oversubscribes_under_concurrent_load(self):
        total = 5
        budget = ThreadBudget(total)
        lock = threading.Lock()
        in_use = [0]
        peak = [0]
        errors = []

        def work(i):
            with budget.worker():
                for _ in range(20):
                    with budget.threads(max_threads=3) as n:
                        if not 1 <= n <= 3:
                            errors.append(n)
                        with lock:
                            in_use[0] += n
                            peak[0] = max(peak[0], in_use[0])
                        time.sleep(0.001 * (i % 3))
                        with lock:
                            in_use[0] -= n

        workers = [threading.Thread(target=work, args=(i,)) for i in range(total)]
        for w in workers:
            w.start()
        for w in workers:
            w.join(10)
        self.assertFalse(any(w.is_alive() for w in workers), "deadlock")
        self.assertEqual(errors, [])
        self.assertLessEqual(peak[0], total)
        self.assertEqual(in_use[0], 0)
        with budget.threads() as n:
            self.assertEqual(n, total)

    def test_zero_max_threads_means_one(self):
        budget = ThreadBudget(4)
        with budget.threads(max_threads=0) as n:
            self.assertEqual(n, 1)

    def test_invalid_total(self):
        with self.assertRaises(ValueError):
            ThreadBudget(0)

    def test_cannot_resize_while_in_use(self):
        budget = ThreadBudget(2)
        with budget.threads():
            with self.assertRaises(RuntimeError):
                budget.set_total(4)
        budget.set_total(4)
        self.assertEqual(budget.total, 4)


class AvailableCpusTest(unittest.TestCase):
    def test_cgroup_quota_limits_cpus(self):
        with mock.patch.object(_wrappers, "_cgroup_cpu_quota", return_value=1):
            self.assertEqual(_wrappers.available_cpus(), 1)

    def test_no_quota_uses_affinity(self):
        with mock.patch.object(_wrappers, "_cgroup_cpu_quota", return_value=None):
            self.assertGreaterEqual(_wrappers.available_cpus(), 1)

    def test_cgroup_v2_quota_is_parsed(self):
        files = {"/sys/fs/cgroup/cpu.max": "250000 100000\n"}

        def fake_open(path, *a, **kw):
            if path in files:
                return mock.mock_open(read_data=files[path])()
            raise FileNotFoundError(path)

        with mock.patch("builtins.open", side_effect=fake_open):
            self.assertEqual(_wrappers._cgroup_cpu_quota(), 3)
        files["/sys/fs/cgroup/cpu.max"] = "max 100000\n"
        with mock.patch("builtins.open", side_effect=fake_open):
            self.assertIsNone(_wrappers._cgroup_cpu_quota())


def _msa(*seqs, prefix):
    return MultipleSeqAlignment([SeqRecord(Seq(s), id=f"{prefix}{i}||SPEC{i}", description="")
                                 for i, s in enumerate(seqs)])


class ToolThreadsTest(unittest.TestCase):
    """the external tools must get the reserved number of threads, not all cores of the machine."""

    def setUp(self):
        self.calls = []
        real_popen = abstract_cli.Popen

        def recording_popen(args, **kwargs):
            self.calls.append((args, kwargs.get("env")))
            return real_popen(args, **kwargs)

        patcher = mock.patch.object(abstract_cli, "Popen", side_effect=recording_popen)
        patcher.start()
        self.addCleanup(patcher.stop)
        budget = mock.patch.object(_wrappers, "thread_budget", ThreadBudget(3))
        budget.start()
        self.addCleanup(budget.stop)

    @unittest.skipIf(shutil.which("mafft") is None, "mafft not available")
    def test_mafft_thread_option(self):
        msas = [_msa("MKVLAAGIVALLA", "MKVLAAGIVGLLA", prefix="a"),
                _msa("MKILAAGLVALLS", "MRVLAAGIVALLS", prefix="b")]
        merged = _wrappers.merge_msa(msas)
        self.assertEqual(len(merged), 4)
        args = self.calls[-1][0]
        self.assertIn("--thread", args)
        self.assertEqual(args[args.index("--thread") + 1], "3")

    @unittest.skipIf(shutil.which("FastTree") is None, "FastTree not available")
    def test_fasttree_omp_threads(self):
        msa = _msa("MKVLAAGIVALLA", "MKVLAAGIVGLLA", "MKILAAGLVALLS", "MRVLAAGIVALLS", prefix="p")
        _wrappers.infer_gene_tree(msa)
        args, env = self.calls[-1]
        if _wrappers._fasttree_uses_openmp(args[0]):
            self.assertEqual(env["OMP_NUM_THREADS"], str(min(3, _wrappers.fasttree_max_threads)))
        else:
            self.assertEqual(env["OMP_NUM_THREADS"], "1")

    @unittest.skipIf(shutil.which("FastTree") is None, "FastTree not available")
    def test_single_threaded_fasttree_reserves_one_thread(self):
        msa = _msa("MKVLAAGIVALLA", "MKVLAAGIVGLLA", "MKILAAGLVALLS", "MRVLAAGIVALLS", prefix="p")
        with mock.patch.object(_wrappers, "_fasttree_uses_openmp", return_value=False):
            _wrappers.infer_gene_tree(msa)
        self.assertEqual(self.calls[-1][1]["OMP_NUM_THREADS"], "1")


class ConcurrentLevelsTest(unittest.TestCase):
    """infer_hogs_concurrent runs as many levels at once as the budget has threads and stops on errors."""

    def setUp(self):
        from FastOMA import _infer_subhog
        self.mod = _infer_subhog
        budget = mock.patch.object(_wrappers, "thread_budget", ThreadBudget(32))
        budget.start()
        self.addCleanup(budget.stop)
        # a wide tree: 16 leaves under 8 internal nodes under a root
        from ete3 import Tree
        inner = ",".join(f"(L{i}a,L{i}b)N{i}" for i in range(8))
        self.tree = Tree(f"({inner})root;", format=1)

    def test_level_concurrency_follows_thread_budget(self):
        lock = threading.Lock()
        running = [0]
        peak = [0]

        def level(*args):
            with lock:
                running[0] += 1
                peak[0] = max(peak[0], running[0])
            time.sleep(0.05)
            with lock:
                running[0] -= 1

        with mock.patch.object(self.mod, "singletone_hog_", side_effect=lambda *a: None), \
                mock.patch.object(self.mod, "infer_hogs_this_level", side_effect=level):
            self.mod.infer_hogs_concurrent(self.tree, "r", "p", "f", None)
        # all 8 independent levels run at once with 32 threads (no fixed cap, e.g. the former 6)
        self.assertEqual(peak[0], 8)

    def test_failure_cancels_queued_levels(self):
        started = []

        def level(node, *args):
            started.append(node.name)
            time.sleep(0.05)
            if node.name == "N0":
                raise RuntimeError("boom")

        with mock.patch.object(self.mod, "singletone_hog_", side_effect=lambda *a: None), \
                mock.patch.object(self.mod, "infer_hogs_this_level", side_effect=level), \
                mock.patch.object(_wrappers, "thread_budget", ThreadBudget(1)):
            with self.assertRaises(RuntimeError):
                self.mod.infer_hogs_concurrent(self.tree, "r", "p", "f", None)
        # with a single worker, the levels queued behind the failing one are never started
        self.assertNotIn("root", started)
        self.assertLessEqual(len(started), 2, started)


if __name__ == "__main__":
    unittest.main()
