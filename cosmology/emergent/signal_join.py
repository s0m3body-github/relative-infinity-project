"""Assemble the original 45 trajectories and nine previously unarchived controls."""
import json
import unittest
from . import scheduled, signal_comparison as s
from rip_queue.parallel_reductions import parents
from rip_queue.data import sha
from rip_queue.science import evidence,verdict

NAME = "recurring-cosmos-signals-run"
RECIPE = scheduled.ROOT/"rip_queue"/"recipes"/(NAME+".json")
OLD = {"signal_comparison.py":"5937bb849ce794b9b3b2563a8f69bfd9919708a54881d3ceef39820456e8e21f",
       "test_signal_comparison.py":"5482909674d57e9a057ff56ad23a6b84c1242051b764e8d8c25bf663c545d3e2"}


def replacement(params):
    return "_equal_" in params["part"] and "_left_" in params["part"]


def evaluate():
    sources = {**s.q.SOURCES,"archive":sha(s.ARCHIVE),"study_recipe":sha(RECIPE),
        **{k:sha(scheduled.AREA/k) for k in ("speed_forecast.md","scheduled.py",
            "signal_comparison.md","signal_comparison.py","test_signal_comparison.py")}}
    data,hashes = parents(NAME,replacement)
    rows = {}
    for par,files in data:
        packet = files["reading.json"]
        expected = sources if replacement(par) else {**sources,**OLD}
        if packet["sources"]!=expected or packet["parameters"]!=par:
            raise ValueError("foreign signal control")
        rows[par["part"]] = packet["row"]
    if set(rows)!=set(json.loads(RECIPE.read_bytes())["parameters"]["part"]["choices"]):
        raise ValueError("incomplete signal comparison")
    flags = [k for k,v in rows.items() if "lost" in v]
    result = s.reduce(rows,flags)
    tests = unittest.TextTestRunner(verbosity=2).run(
        unittest.defaultTestLoader.loadTestsFromName(__package__+".test_signal_comparison"))
    if not tests.wasSuccessful():
        flags.append("tests")
    evidence("summary",dict(sources=sources,original=OLD,inputs=hashes,flags=flags,rows=rows,
                            tests=tests.testsRun,**result))
    verdict("gap" if flags else "diagnostic")


if __name__=="__main__":
    evaluate()
