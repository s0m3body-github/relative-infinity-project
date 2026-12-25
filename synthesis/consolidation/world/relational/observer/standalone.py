"""Run the additional review-kit checker without project imports in the calculation."""
from contextlib import redirect_stdout
from io import StringIO
from pathlib import Path
import runpy

from rip_queue.data import sha
from rip_queue.science import evidence, verdict

if __name__=="__main__":
    d = Path(__file__).parent/"calibration"
    files = [Path(__file__),d/"check.py",d/"check_snapshot.py",d/"witnesses.json"]
    log = StringIO()
    with redirect_stdout(log):
        runpy.run_path(str(d/"check_snapshot.py"),run_name="__main__")
    evidence("summary",dict(sources={f.resolve().relative_to(Path.cwd()).as_posix():sha(f)
                                      for f in files},log=log.getvalue()))
    verdict("diagnostic")
