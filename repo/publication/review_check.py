"""Replay the portable review folder without access to the project imports."""
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
from rip_queue.science import work, evidence, verdict

DRAFT = Path("repo/publication/drafts")
BASE = DRAFT / "hidden-phase"
EXTRA = DRAFT / "hidden-phase-review"


def run(mode):
    tmp = work() / "scratch" / "hidden_phase"
    shutil.copytree(BASE, tmp)
    folder = tmp / "review"
    shutil.copytree(EXTRA, folder)
    files = {f.relative_to(folder).as_posix(): hashlib.sha256(f.read_bytes()).hexdigest()
             for f in folder.rglob("*") if f.is_file() and "__pycache__" not in f.parts}
    def execute(name, *args):
        env = dict(os.environ, PYTHONPATH="", OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1")
        cmd = [sys.executable, "-B"] + ([] if name == "replay.py" else ["-S"]) + [name, *args]
        proc = subprocess.run(cmd, cwd=folder, stdout=subprocess.PIPE,
                              stderr=subprocess.STDOUT, text=True, env=env)
        print(name, proc.returncode, proc.stdout[-2000:], flush=True)
        if proc.returncode:
            raise ValueError(proc.stdout[-1000:])
        return proc.stdout
    if mode == "band":
        rows = execute("band.py")
        ok = "Both rational enclosures passed" in rows
    elif mode == "jump":
        rows = execute("jump.py")
        ok = "Jump and residue algebra passed" in rows
    elif mode == "speed":
        rows = execute("speed.py", "--quick")
        ok = "Strict speed ordering verified" in rows
    elif mode == "edges":
        rows = execute("edges.py")
        ok = "Both rational edge tests passed" in rows
    elif mode == "resolution":
        rows = execute("resolution.py")
        ok = "Checked 267 profiles and four box corners" in rows
    elif mode == "temporal":
        rows = execute("replay.py")
        ok = "Temporal fits 54 verified" in rows and "267 phases" in rows
    elif mode == "records":
        rows = execute("check.py")
        ok = "128 finite" in rows and "Spatial comparison" in rows
    elif mode == "cells":
        rows = json.loads(execute("cells.py", "--check", "data/cells.csv.gz"))
        ok = rows == json.loads((folder/"data/cells.json").read_text()) and rows["rows"] == 217809
    elif mode == "contrast":
        rows = execute("contrast.py")
        ok = "Distances 9 15" in rows and "Distances 12 14" in rows
    elif mode == "linear":
        rows = json.loads(execute("linear/budget.py"))
        ref = json.loads(Path("synthesis/consolidation/returns/pattern/continuum-audit.json").read_text())
        ok = all(rows[k] == ref[k] for k in ("witness", "budget", "readings"))
    else:
        raise ValueError(mode)
    return dict(ok=ok, mode=mode, report=rows, files=files)


if __name__ == "__main__":
    result = run(sys.argv[1])
    evidence("reading", result)
    verdict("pass" if result["ok"] else "gap")
