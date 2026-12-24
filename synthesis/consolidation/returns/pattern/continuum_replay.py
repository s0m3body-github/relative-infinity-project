"""Run the supplied file unchanged, forcing its optional witness check to run."""
import contextlib
import io
import os
from pathlib import Path
import runpy
import sys
import zipfile

import numpy as np
from rip_queue.data import sha
from rip_queue.science import evidence, verdict

HERE = Path(__file__).resolve().parent


def replay():
    if not __debug__:
        raise RuntimeError("The supplied certificate needs assertions")
    bundle = HERE/"phase_continuum.zip"
    code = HERE/"continuum_check.py"
    witness = HERE/"circle-margin.json"
    with zipfile.ZipFile(bundle) as z:
        for name in ("continuum_check.py", "continuum_note.md"):
            if z.read(name) != (HERE/name).read_bytes():
                raise ValueError("archive mismatch")
    output = io.StringIO()
    with contextlib.chdir(HERE), contextlib.redirect_stdout(output):
        state = runpy.run_path(os.fspath(code), run_name="__main__")
    if len(state.get("coeff", ())) != 4 or state["N"] != 524288:
        raise ValueError("missing rational check or changed mesh")
    return dict(python=sys.version, numpy=np.__version__, source=sha(code), archive=sha(bundle),
                witness=sha(witness), transcript=output.getvalue().splitlines(),
                rows=state["Y"].tolist(), direction=state["p"].tolist())


if __name__ == "__main__":
    evidence("reading", replay())
    verdict("diagnostic")
