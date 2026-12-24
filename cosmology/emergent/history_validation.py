"""Verify the clock ratio error budget separately from the reported replays."""
import sys
import unittest
from pathlib import Path
import json
import numpy as np
from rip_queue.data import sha
from rip_queue.parallel_reductions import parents
from rip_queue.science import evidence, verdict
from . import history_limits as a

EXPECTED = {"interim":"1be637cfae0e4d75a52bcc75461e0b49","full":"6159c4bc33ac408aa8d25a9c3bc45391"}


def check_ratio():
    t = np.arange(961)/4
    b = .8*t
    unit = np.spacing(b)
    errors = abs(np.array(a.j.spatial.ratios(np.array([t,b]),t,t)))
    bound = 1.e6*(.5*(unit[:-1]+unit[1:])/(.8*.25)+4*np.finfo(float).eps)
    exact = max(abs(v) for v in a.j.spatial.ratios(np.array([t,.75*t]),t,t))
    return dict(binary=exact,original=float(errors.max()),old_threshold=1.e-10,
                budget=float(max(bound)),worst_fraction=float(max(errors/bound)))


def evaluate(scope):
    packets,ids = parents("recurring-cosmos-history-limits")
    if set(ids)!={EXPECTED[scope]}:
        raise ValueError("unexpected review")
    parent = packets[0][1]["summary.json"]
    files = ("history_limits.py","history_limits.md","test_history_limits.py","joint_history.py")
    checksums = {k:sha(a.scheduled.AREA/k) for k in files}
    if (parent["mode"]!=scope or parent["profiles"]!=(65 if scope=="interim" else 66)
            or parent["sources"]!=checksums):
        raise ValueError("invalid input records")
    flags = [t for t in parent["flags"] if t!="tests"]
    groups = parent["groups"]
    table = {}
    for factor in [1,2,4,8,16,32]:
        group = groups[f"{factor}_{factor}"]
        v = group["mapped"]
        block = dict(grids=group["grids"],raw_rms=v["rms"],raw_max=v["peak"],
                     whole_cycle=group["own"][-1],step=group["own_change"],signal=group["matched"])
        if "limit_rms" in v:
            old = groups["1_1"]["mapped"]
            block.update(estimated_rms=v["limit_rms"],rms_improvement=old["limit_rms"]/v["limit_rms"],
                         estimated_max=v["limit_peak"],limit14=v["limit14"],
                         prediction14=v["predicted14"],limit14_change=abs(v["older14"]-v["limit14"]),
                         scaled14=v["limit14"]*factor**2,local_error=v["limit_model_rms"],
                         refinement_ratio=v["order_ratio"],coarse_limit_gap=v["coarse_limit_gap"],
                         quarter_rms=group["quarter"]["limit_rms"])
            if factor>1:
                prior = groups[f"{factor//2}_{factor//2}"]["mapped"]
                block.update(rms_suppression=prior["limit_rms"]/v["limit_rms"],
                             cycle14_suppression=prior["limit14"]/v["limit14"])
        table[str(factor)] = block
    suites = unittest.defaultTestLoader.loadTestsFromNames(
        [__package__+".test_history_limits",__package__+".test_joint_history"])
    tests = unittest.TextTestRunner(verbosity=2).run(suites)
    if not tests.wasSuccessful():
        flags.append("tests")
    return dict(mode=scope,inputs=ids,original_flags=parent["flags"],flags=flags,
                tests=tests.testsRun,comparison=table,rounding=check_ratio(),
                sources={**checksums,**{k:sha(a.scheduled.AREA/k) for k in (
                    "test_joint_history.py","history_validation.py")}})


if __name__=="__main__":
    result = evaluate(sys.argv[1])
    evidence("summary",result)
    verdict("gap" if result["flags"] else "diagnostic")
