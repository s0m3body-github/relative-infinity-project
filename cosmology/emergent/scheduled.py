"""Common evidence handling for the frozen scalar speed and clock experiments."""
import json
import sys
import unittest
from pathlib import Path
from rip_queue.data import sha
from rip_queue.science import evidence,verdict
from synthesis.consolidation.shear.summarize import collect

AREA = Path(__file__).parent
ROOT = AREA.parents[1]


def study(name,mod,depends,trial,reduce,*,protocol=None):
    recipe = "recurring-cosmos-"+name+"-run"
    path = ROOT/"rip_queue"/"recipes"/(recipe+".json")
    grid = dict(part=json.loads(path.read_bytes())["parameters"]["part"]["choices"])
    sources = {**depends,"study_recipe":sha(path),**{k:sha(AREA/k) for k in (
        "speed_forecast.md","scheduled.py",protocol or mod+".md",mod+".py","test_"+mod+".py")}}
    if len(sys.argv)>1:
        key = sys.argv[1]
        try:
            row = trial(key)
            json.dumps(row,allow_nan=False)
        except (ArithmeticError,ValueError) as e:
            row = dict(lost=str(e))
        evidence("reading",dict(parameters=dict(part=key),sources=sources,row=row))
        verdict("diagnostic")
        return
    jobs,inputs = collect(recipe,grid,lambda v:v["sources"]==sources)
    rows = {k:jobs[k,]["row"] for k in grid["part"]}
    flags = [k for k,v in rows.items() if "lost" in v]
    result = reduce(rows,flags)
    tests = unittest.TextTestRunner(verbosity=2).run(
        unittest.defaultTestLoader.loadTestsFromName(__package__+".test_"+mod))
    if not tests.wasSuccessful():
        flags.append("tests")
    evidence("summary",dict(sources=sources,inputs=inputs,tests=tests.testsRun,
                             flags=flags,rows=rows,**result))
    verdict("gap" if flags else "diagnostic")
