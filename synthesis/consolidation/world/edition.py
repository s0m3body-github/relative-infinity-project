"""Apply the reduced law to the original, supplemented 261-case edition."""
from collections import Counter
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

from repo.publication.diligence.reconcile import assemble,OVERLAY
from rip_queue.data import sha
from rip_queue.science import evidence,verdict,work
from . import readings as r, more

HERE = Path(__file__).parent
GROUPS = {**r.G,**more.GROUPS}
GRID = dict(part=["tests","laboratory",*(p+"."+k for p in r.PREPS for k in GROUPS)])
SOURCES = {**r.SOURCES,**{f:sha(HERE/f) for f in ("more.py","test_more.py","edition.py")},
           "supplement":sha(OVERLAY)}


def in_edition(part):
    if len(r.simulator.CASES)!=261:
        raise ValueError("use the released simulator")
    if part=="tests":
        tests = unittest.defaultTestLoader.loadTestsFromNames(
            [__package__+".test_"+k for k in ("readings","more","crossing")]+["simulator.test_world"])
        result = unittest.TextTestRunner().run(tests)
        if not result.wasSuccessful():
            raise ArithmeticError("failed study control")
        return result.testsRun
    if part=="laboratory":
        return r.laboratory()
    prep,group = part.split(".")
    reader = r.read if group in r.G else more.read
    rows = {case:r.one(prep,case,reader) for case in GROUPS[group]}
    return rows


def run(part):
    with tempfile.TemporaryDirectory(dir=work()) as folder:
        root = Path(folder)
        assemble(root)
        code = ("import sys,json; from synthesis.consolidation.world.edition import in_edition;"
                "print(json.dumps(in_edition(sys.argv[1]),allow_nan=False))")
        p = subprocess.run([sys.executable,"-B","-c",code,part],cwd=root,text=True,
                           env=dict(os.environ,PYTHONPATH=""),capture_output=True)
        if p.returncode:
            raise RuntimeError(p.stderr[-2000:])
        return json.loads(p.stdout)


def reduce_grid(data,ids):
    if set(data)!={(k,) for k in GRID["part"]}:
        raise ValueError("incomplete comparison")
    views = {}
    for prep in r.PREPS:
        rows = {case:z for group in GROUPS for case,z in data[prep+"."+group,]["row"].items()}
        if set(rows)!={case for group in GROUPS.values() for case in group}:
            raise ValueError("missing instrument")
        views[prep] = rows
    if views["ideal"]!=views["stage-survival"]:
        raise ValueError("separate preparation results required")
    rows = views["ideal"]
    register = r.coverage.read("coverage.json")
    entries = register["entries"]
    audit = r.partition(entries,rows)
    regressions = [k for k,z in rows.items() if z["standard"]=="PASS" and not z["passed"]]
    if (len(entries)!=82 or len(audit["remaining"])+len(audit["shared"])!=82 or
        r.archive("regression")["tests"]["failures"]):
        raise ValueError("prior controls changed")
    return dict(sources=SOURCES,inputs=ids,edition=register["edition"],preparations=r.PREPS,
                review=audit,regressions=regressions,tests=data["tests",]["row"],
                statuses=dict(Counter(("PASS" if z["passed"] else "GAP")+"/"+z["standard"] for z in rows.values())),
                laboratory=data["laboratory",]["row"],readings=rows)


if __name__=="__main__":
    if len(sys.argv)>1:
        part = sys.argv[1]
        evidence("reading",dict(parameters=dict(part=part),sources=SOURCES,row=run(part)))
        verdict("diagnostic")
    else:
        results = reduce_grid(*r.collect("world-edition-run",GRID,lambda z:z["sources"]==SOURCES))
        evidence("summary",results)
        verdict("gap" if results["regressions"] or results["review"]["remaining"] else "diagnostic")
