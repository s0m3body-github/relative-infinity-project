"""Parallel preparation and independent reduction of the portable speed table."""
from importlib.util import module_from_spec, spec_from_file_location
from pathlib import Path
import shutil
import sys
from rip_queue.data import sha
from rip_queue.science import work, evidence, verdict
from synthesis.consolidation.shear.summarize import collect

DRAFT = Path("repo/publication/drafts")
BASE = DRAFT / "hidden-phase"
EXTRA = DRAFT / "hidden-phase-review"
PARTS = 32


def load():
    tmp = work() / "scratch" / "hidden_phase"
    (tmp / "review/data").mkdir(parents=True, exist_ok=True)
    shutil.copyfile(BASE / "verify.py", tmp / "verify.py")
    shutil.copyfile(EXTRA / "data/branch.json", tmp / "review/data/branch.json")
    script = tmp / "review/speed.py"
    shutil.copyfile(EXTRA / "speed.py", script)
    spec = spec_from_file_location("speed", script)
    m = module_from_spec(spec)
    spec.loader.exec_module(m)
    return m, [sha(x) for x in (script, tmp / "verify.py", tmp / "review/data/branch.json")]


def main():
    m, source = load()
    if len(sys.argv)>1:
        part = sys.argv[1]
        rows = [m.nodes(*job) for job in m.tasks()[int(part)::PARTS]]
        evidence("reading", dict(parameters=dict(part=part),source=source,rows=rows))
        verdict("diagnostic")
        return
    grid = dict(part=list(map(str,range(PARTS))))
    parents, hashes = collect("recurring-speed-run",grid,lambda r:r["source"]==source)
    found = {}
    for (part,), packet in parents.items():
        rows = packet["rows"]
        if [(r["n"],r["i"]) for r in rows] != m.tasks()[int(part)::PARTS]:
            raise ValueError("unexpected panel order")
        found.update(((r["n"],r["i"]),r) for r in rows)
    ordered = [found[k] for k in m.tasks()]
    evidence("nodes", ordered)
    score = m.audit(ordered)
    evidence("summary", dict(source=source, inputs=hashes, **score))
    verdict("pass" if score["verified"] else "gap")


if __name__=="__main__":
    main()
