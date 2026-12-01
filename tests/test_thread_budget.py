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
        env = self.calls[-1][1]
        self.assertEqual(env["OMP_NUM_THREADS"], str(min(3, _wrappers.fasttree_max_threads)))


if __name__ == "__main__":
    unittest.main()
