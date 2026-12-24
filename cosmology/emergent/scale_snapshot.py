"""Prespecified subsets of the slowest measurements, retained beside both full reductions."""
from pathlib import Path
import json
import sys
import unittest
import numpy as np
from rip_queue.parallel_reductions import parents
from rip_queue.science import evidence,verdict
from rip_queue.data import sha
from . import scheduled,scale_replay as fast, log_release as free, signed_scales as chart

TAG = {"detector":"recurring-cosmos-scale-replay-run","release":"recurring-cosmos-log-release-run"}
PIN = {"detector":"c51c5ea796d2177d88cd92a16bad764884bad2cd","release":"05e843ced929aa7d90d9255b3e73d9d1254eadf1"}


def review():
    full = len(sys.argv)>1 and sys.argv[1]=="complete"
    packets,ids = parents(tuple(TAG.values()),lambda p:len(p["part"].split("_")))
    rows = {"detector":{},"release":{}}
    for path in Path("/parents").glob("*.json"):
        e = json.loads(path.read_bytes())
        key = e["run"]["parameters"]["part"]
        name = "detector" if len(key.split("_"))==3 else "release"
        if e["run"]["revision"]!=PIN[name] or e["run"]["recipe"]!=TAG[name]:
            raise ValueError("unexpected source")
        v = e["files"]["reading.json"]["data"]
        if v["parameters"]["part"]!=key:
            raise ValueError("wrong key")
        rows[name][key] = v["row"]
    grid = {f"{i}_{s}_{tag}" for i in "ABC" for s in (8,16,32,64)
           for tag in (("base","coarse") if s==16 else ("base","coarse","long","source","strong"))}
    pilot = {f"{pair}_{k}_{s}_{n}" for pair in ("AB","AC") for s in (1,2,4)
             for k in ("B_ready","B_quiet","B_plain","none_ready") for n in (12,24,48)}
    if full:
        recipe = scheduled.ROOT/"rip_queue"/"recipes"/(TAG["detector"]+".json")
        grid = set(json.loads(recipe.read_bytes())["parameters"]["part"]["choices"])
        pilot = set()
    if set(rows["detector"])!=grid or set(rows["release"])!=pilot:
        raise ValueError("grid")
    flags = [k for tab in rows.values() for k,v in tab.items() if "lost" in v]
    series = fast.reduce(rows["detector"],flags)["series"]
    release = {} if full else free.reduce(rows["release"],flags)["series"]
    plotted,figures = {},{}
    for letter,power in (("B",2),("C",4)):
        subset = series[letter]
        signs = {int(s):row["base"]["ppm"] for s,row in subset.items()}
        steps = {int(s):np.array(row["base"]["ppm"])-row["coarse"]["ppm"] for s,row in subset.items()}
        data,plotted[letter] = chart.summarize(signs,power,steps)
        desc = "Ordinary" if power==2 else "Matched"
        figures[letter] = chart.svg(data,desc+" clocks in the finite region",
            "Phase ratios with a 96-unit periodic detector region. Check the effect of changing its length.","²" if power==2 else "⁴")
    suite = unittest.defaultTestLoader.loadTestsFromName(__package__+".test_scale_replay")
    checks = unittest.TextTestRunner(verbosity=2).run(suite)
    if not checks.wasSuccessful():
        flags.append("tests")
    evidence("summary",dict(flags=flags,tests=checks.testsRun,series=series,release=release,plotted=plotted,svg=figures,
        inputs=ids,sources={k:sha(scheduled.AREA/k) for k in ("scale_replay.py","log_release.py",
            "signed_scales.py","scale_snapshot.py")}))
    verdict("gap" if flags else "diagnostic")


if __name__=="__main__":
    review()
