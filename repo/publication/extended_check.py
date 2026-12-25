"""Collect the frozen clock paper numbers and drawings in the research queue."""
import contextlib
import io
import json
from pathlib import Path
import sys
import shutil
import unittest
import platform
from importlib.metadata import version
from rip_queue.science import evidence, verdict

src = Path(__file__).resolve().parents[2]/"cosmology"/"emergent"/"extended-clocks"
area = src.parent
sys.path.insert(0,str(src))
import verify

d = verify.extract(area)
evidence("readings",d)
buf = io.StringIO()
with contextlib.redirect_stdout(buf):
    verify.check(d)
print(buf.getvalue())
if (src/"figures.py").exists():
    import figures
    evidence("illustrations",figures.draw(d))
tests = ("moment_response", "clock_directions", "clock_path_order", "moment_tangent",
         "slow_history", "spatial_history", "charge_shift")
suite = unittest.defaultTestLoader.loadTestsFromNames(
    ["cosmology.emergent.test_"+name for name in tests])
log = io.StringIO()
outcome = unittest.TextTestRunner(stream=log,verbosity=2).run(suite)
print(log.getvalue())
info = {"python":platform.python_version(), **{item:version(item) for item in ("numpy","scipy","numba")}}
flags = [] if outcome.wasSuccessful() else ["tests"]
evidence("summary",dict(stdout=buf.getvalue(),node=bool(shutil.which("node")),
                        chrome=bool(shutil.which("google-chrome")),flags=flags,
                        environment=info, tests=outcome.testsRun, log=log.getvalue()))
verdict("gap" if flags else "diagnostic")
