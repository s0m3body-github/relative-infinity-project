"""Join the original 90 packets and the 18 replacement preloaded solutions."""
import json
from pathlib import Path
from rip_queue.parallel_reductions import parents
from rip_queue.science import evidence,verdict
from . import survey as s

PREVIOUS = "4cbaf26b5d3991719c382315c0dfa8458476c899"
OLD = {**s.SOURCES,"memory.py":"ddfd83a38323e99ffbab8d98c4bddab7fed42b61f0285d7c0160892ac4692f74",
       "survey.py":"5423f897f1e9198fbd573c281f37b410c9277918da9085e69f1e9d6141d2fab5",
       "test_memory.py":"084591728d38c384516ffdedab9928fa103cf7bc65496ed66981019aa8af9ce3"}


def replacement(params):
    return not params or "_flat_" in params["part"] and params["part"].endswith("_warm")


def recover():
    packets,ids = parents((s.NAME,"world-expansion-memory-check"),revision_group=replacement)
    data,checks = {},None
    revisions = {}
    for path in Path("/parents").glob("*.json"):
        run = json.loads(path.read_bytes())["run"]
        key = "replacement" if replacement(run["parameters"]) else "previous"
        revisions[key] = run["revision"]
    if revisions["previous"]!=PREVIOUS or len(ids)!=109:
        raise ValueError("unexpected inputs")
    for params,files in packets:
        if not params:
            checks = files["summary.json"]
            continue
        trial = files["reading.json"]
        if trial["sources"]!=(s.SOURCES if replacement(params) else OLD) or trial["parameters"]!=params:
            raise ValueError(params)
        data[params["part"],] = trial
    if not checks["ok"] or checks["tests"]!=5 or set(data)!={(p,) for p in s.GRID["part"]}:
        raise ValueError("incomplete")
    z = s.summarize(data,{k:v for k,v in ids.items() if json.loads(
        (Path("/parents")/(k+".json")).read_bytes())["run"]["parameters"]})
    z["recovery"] = dict(revisions=revisions,inputs=ids,checks=checks,previous=OLD,
                         source=s.sha(Path(__file__)))
    return z


if __name__=="__main__":
    result = recover()
    evidence("summary",result)
    verdict("gap" if result["flags"] or result["missed"] else "diagnostic")
