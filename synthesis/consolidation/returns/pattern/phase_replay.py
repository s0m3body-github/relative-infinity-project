"""Preserve the standalone NumPy program and its printed output unchanged."""
import contextlib
import io
from pathlib import Path
import runpy

from rip_queue.data import sha
from rip_queue.science import evidence, verdict

if __name__ == "__main__":
    path = Path(__file__).with_name("phase_check.py")
    output = io.StringIO()
    with contextlib.redirect_stdout(output):
        runpy.run_path(str(path), run_name="__main__")
    evidence("reading", dict(source=sha(path), lines=output.getvalue().splitlines()))
    verdict("diagnostic")
