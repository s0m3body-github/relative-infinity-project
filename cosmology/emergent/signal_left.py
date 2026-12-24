"""Strict detector for the historical nine leftward equal-clock controls."""
import json
import unittest
from rip_queue.data import sha
from rip_queue.science import evidence,verdict
from synthesis.consolidation.shear.summarize import collect
from . import scheduled,signal_comparison as s
from .signal_join import NAME,RECIPE,replacement

PATH = scheduled.ROOT/"rip_queue"/"studies"/"recurring-cosmos-signals-left.json"
SCORE = "recurring-cosmos-signals-left-score"


def definition():
    return json.loads(PATH.read_bytes())


def manifest():
    return definition()["stages"][0]["grid"]["part"]


def all_parts():
    return json.loads(RECIPE.read_bytes())["parameters"]["part"]["choices"]


def grid(parts):
    required = {k for k in all_parts() if replacement({"part":k})}
    if len(parts)!=9 or set(parts)!=required:
        raise ValueError("unexpected leftward equal-clock controls")
    return {"part":parts}


def main():
    sources = {**s.q.SOURCES,"archive":sha(s.ARCHIVE),"study_recipe":sha(RECIPE),
        **{k:sha(scheduled.AREA/k) for k in ("speed_forecast.md","scheduled.py",
            "signal_comparison.md","signal_comparison.py","test_signal_comparison.py")}}
    parts = manifest()
    packets,inputs = collect(NAME,grid(parts),lambda v:v["sources"]==sources)
    rows = {key:packets[key,]["row"] for key in parts}
    flags = [k for k,v in rows.items() if "lost" in v]
    result = s.reduce(rows,flags)
    for k,v in rows.items():
        if "lost" not in v and (v["previous"] is not None or
            set(v["gates"])!={str(d) for d in s.GATES} or result["equal_checks"][k]>1.e-9):
            flags.append(k+" equality or protocol")
    suite = unittest.TestSuite(unittest.defaultTestLoader.loadTestsFromName(__package__+"."+mod)
                               for mod in ("test_signal_comparison","test_signal_left"))
    tests = unittest.TextTestRunner(verbosity=2).run(suite)
    if not tests.wasSuccessful():
        flags.append("tests")
    evidence("summary",dict(sources=sources,detector=sha(scheduled.AREA/"signal_left.py"),
        study=sha(PATH),inputs=inputs,tests=tests.testsRun,flags=flags,rows=rows,
        equal_checks=result["equal_checks"],max_cycles=max(result["equal_checks"].values(),default=None)))
    verdict("gap" if flags else "diagnostic")


if __name__=="__main__":
    main()
