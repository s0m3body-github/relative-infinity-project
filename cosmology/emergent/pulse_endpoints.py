"""Independent short-ring comparison while the larger ring evolves."""
import json
import unittest
from pathlib import Path
import numpy as np
from rip_queue.data import sha
from rip_queue.parallel_reductions import parents
from rip_queue.science import evidence, verdict
from . import scheduled, pulse_variation as v

NAME = "recurring-cosmos-pulse-resolution-run"


def collect():
    manifest = scheduled.ROOT / "rip_queue" / "recipes" / (NAME+".json")
    keys = json.loads(manifest.read_bytes())["parameters"]["part"]["choices"]
    wanted = {k for k in keys if k.split("_")[2]=="384"}
    inputs,hashes = parents(NAME)
    jobs = {}
    for params,files in inputs:
        reading = files["reading.json"]
        sources = reading["sources"]
        if (reading["parameters"]!=params or sources["study_recipe"]!=sha(manifest)
                or sources["duration"]!=sha(v.PRIOR)
                or sources["pulse_variation.py"]!=sha(scheduled.AREA/"pulse_variation.py")):
            raise ValueError("unexpected parent")
        jobs[params["part"]] = reading["row"]
    if set(jobs)!=wanted:
        raise ValueError("require the complete length-384 sweep")
    return jobs,hashes


def evaluate(rows):
    original = json.loads(v.PRIOR.read_bytes())
    summary = {}
    for shape in v.p.J:
        table = summary[shape] = {}
        for T in v.p.DURATIONS:
            old = original["series"]["passive_"+shape][str(T)]
            def at(n,factor=1,strength=1):
                return rows[f"{shape}_{T}_384_{n}_{factor}_{strength}"]
            source = at(12)
            def compare(name):
                def metric(item):
                    return item["even"][name]
                y = metric(source)
                x = metric(at(8))
                result = dict(phase=y,prediction=old["derivative"],
                              ratio=y/old["derivative"],carrier=source["carrier"][name],
                              mesh_change=abs(y-x),coarse_change=abs(x-metric(at(6))),
                              filter_change=abs(x-metric(at(8,1,2))),time_change=abs(x-metric(at(8,2))))
                if T%2==0 and str(T//2) in table and y!=0:
                    result["suppression"] = table[str(T//2)][name]["phase"]/y
                if name in ("cut","end"):
                    result["old_minus_weak"] = old[name]-y
                    result["old_mesh"] = old[name+"_change"]
                return result
            table[str(T)] = dict(**{k:compare(k) for k in ("cut","end","mean")},
                slope=source["even"]["slope"],span=source["even"]["span"],
                charge_fine=float(np.max(source["checks"])))
    return summary


if __name__=="__main__":
    rows,hashes = collect()
    flags = [k for k,r in rows.items() if "lost" in r]
    tests = unittest.TextTestRunner(verbosity=2).run(
        unittest.defaultTestLoader.loadTestsFromName(__package__+".test_pulse_variation"))
    if not tests.wasSuccessful():
        flags.append("tests")
    evidence("summary",dict(inputs=hashes,tests=tests.testsRun,flags=flags,rows=rows,
             sources={k:sha(scheduled.AREA/k) for k in ("pulse_variation.py",
                 "test_pulse_variation.py","pulse_endpoints.py","pulse_duration_results.json")},
             series=evaluate(rows) if all("lost" not in x for x in rows.values()) else {}))
    verdict("gap" if flags else "diagnostic")
