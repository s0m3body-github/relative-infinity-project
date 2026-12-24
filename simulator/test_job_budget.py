"""Cross-process admission for local tests and sparse collision solves."""

from pathlib import Path
import subprocess
import sys
import tempfile
import unittest


@unittest.skipUnless(sys.platform.startswith("linux"), "Linux container locks")
class JobBudget(unittest.TestCase):
    def test_solver_request_clamps_workers_and_native_threads(self):
        from simulator.job_budget import try_acquire

        script = """
import os, sys
from simulator import job_budget as b
os.environ['container'] = 'test'
b.LOCK_PATH = sys.argv[1]
os.environ.update({name: '8' for name in b.THREAD_SETTINGS})
workers = b.solver_workers(30)
print(workers, *[os.environ[name] for name in b.THREAD_SETTINGS], flush=True)
sys.stdin.buffer.read(1)
"""
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "slots"
            with path.open("w+b") as owner, subprocess.Popen(
                [sys.executable, "-S", "-c", script, str(path)],
                stdin=subprocess.PIPE,
                stdout=subprocess.PIPE,
            ) as child:
                try:
                    self.assertEqual(child.stdout.readline().split(), [b"1"] * 6)
                    self.assertFalse(try_acquire(owner.fileno()))
                finally:
                    child.stdin.close()
            self.assertEqual(child.returncode, 0)

    def test_four_slots_and_exclusive_solve(self):
        import fcntl
        from simulator.job_budget import try_acquire, SLOTS

        self.assertEqual(SLOTS, 4)
        script = """
import fcntl, sys
with open(sys.argv[1], 'r+b') as f:
    fcntl.lockf(f, fcntl.LOCK_EX, int(sys.argv[2]))
    print('ready', flush=True)
    sys.stdin.buffer.read(1)
"""
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "slots"
            with path.open("w+b") as owner:
                for occupied in (3, 4):
                    with subprocess.Popen(
                        [sys.executable, "-S", "-c", script, str(path), str(occupied)],
                        stdin=subprocess.PIPE,
                        stdout=subprocess.PIPE,
                    ) as holder:
                        try:
                            self.assertEqual(holder.stdout.readline(), b"ready\n")
                            self.assertFalse(
                                try_acquire(owner.fileno(), exclusive=True)
                            )
                            self.assertEqual(try_acquire(owner.fileno()), occupied == 3)
                            fcntl.lockf(owner, fcntl.LOCK_UN, 0)
                        finally:
                            holder.stdin.close()
                self.assertTrue(try_acquire(owner.fileno(), exclusive=True))

    def test_killed_holder_releases_the_whole_range(self):
        from simulator.job_budget import try_acquire

        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "slots"
            with path.open("w+b") as owner, subprocess.Popen(
                [
                    sys.executable,
                    "-S",
                    "-c",
                    "import fcntl,signal,sys\nf=open(sys.argv[1],'r+b')\n"
                    "fcntl.lockf(f,fcntl.LOCK_EX,4)\nprint('ready',flush=True)\nsignal.pause()",
                    str(path),
                ],
                stdout=subprocess.PIPE,
            ) as child:
                try:
                    self.assertEqual(child.stdout.readline(), b"ready\n")
                    self.assertFalse(try_acquire(owner.fileno()))
                finally:
                    child.kill()
                    child.wait()
                self.assertTrue(try_acquire(owner.fileno(), exclusive=True))
