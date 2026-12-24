"""Audit the recovered summaries against a compatible uniform reference."""
import sys
import unittest
import json
from pathlib import Path
import numpy as np
from rip_queue.parallel_reductions import parents
from rip_queue.science import evidence,verdict
from rip_queue.data import sha
from . import scheduled,scale_replay as fast

TARGETS = {"interim":("snapshot","f44f62b599064b11920a422bc2f15cfb",123),
           "full":("complete","a21b55c43f3143e4942e6a36ac6d2575",123)}


def main(scope):
    recipe,expected,count = TARGETS[scope]
    packets,ids = parents("recurring-cosmos-scale-"+recipe)
    if set(ids)!={expected}:
        raise ValueError("unexpected parent")
    path = next(Path("/parents").glob("*.json"))
    if json.loads(path.read_bytes())["run"]["revision"]!="bfad5814e4603df7085bdda167d8eae8da6af849":
        raise ValueError("unexpected revision")
    ref = packets[0][1]["summary.json"]
    if len(ref["inputs"])!=count or ref["sources"]["scale_replay.py"]!=sha(scheduled.AREA/"scale_replay.py"):
        raise ValueError("changed readings")
    grids = [fast.CASES[k] for k in fast.CASES]
    for ns,n,L,m,e in grids:
        if n*m%4 or 8*n*m%ns:
            raise ValueError("incompatible production grid")
    flags = [x for x in ref["flags"] if x!="tests"]
    errors = {}
    for letter,series in ref["series"].items():
        for s,record in series.items():
            value = record["base"]
            if abs(np.mean(np.square(value["ppm"]))**.5-value["rms"])>1.e-12:
                flags.append(letter+s+" rms")
            errors[letter+s] = dict(dt=max(v["time_shift"] for v in record.values()),
                ppm=max(v["time_bound"] for v in record.values()))
    tests = unittest.TextTestRunner(verbosity=2).run(
        unittest.defaultTestLoader.loadTestsFromName(__package__+".test_scale_replay"))
    if not tests.wasSuccessful():
        flags.append("tests")
    evidence("summary",dict(scope=scope,inputs=ids,original_flags=ref["flags"],flags=flags,
        tests=tests.testsRun,timing=errors,source=sha(scheduled.AREA/"test_scale_replay.py")))
    verdict("gap" if flags else "diagnostic")


if __name__=="__main__":
    main(sys.argv[1])
