"""Check the exact portable replay and validate the shape of the pending comparison."""
from contextlib import redirect_stdout
from io import StringIO
from pathlib import Path
import json
import runpy
import sys
import numpy as np
from rip_queue.science import evidence, verdict

base = Path("repo/publication/drafts/hidden-phase-review").resolve()
sys.path.insert(0,str(base))
from chromatic import check
import transient as t


def main(name):
    stream = StringIO()
    with redirect_stdout(stream):
        runpy.run_path(str(base/name),run_name="__main__")
    return json.loads(stream.getvalue())


def table(name):
    return json.loads((base/"data"/(name+".json")).read_text())


def check_replay():
    result = main("returns.py")
    def key(r):
        return tuple(r["case"])
    old = {key(r):r for r in table("panel-counts")["counts"]}
    seen = set()
    for r in result["panel"]["counts"]:
        k = (r["panel"],r["law"],r["observer"],r["time"],r["mode"],
             ("coarse","medium","fine")[r["level"]],str(r["width"]/200))
        check(r["count"]==old[k]["count"] and r.get("sensitivity")==old[k]["sensitivity"],k)
        seen.add(k)
    check(seen==set(old) and len(old)==1080,"panel coverage")
    # Original score loops over phases first. Replay loops over times first.
    def ordered(flags):
        return sorted(flags,key=lambda r:(r[0],r[1],r[2]["time"]))
    check(ordered(result["refinement"]["flags"])==ordered(table("sensitive-score")["flags"]),
          "pair flags")
    held = result["launch"]["frozen"]
    for law in ("thirring","linear"):
        check(held[law]["incompatible"]==table("launch-score")[law]["incompatible"],"calls")
    for label in ("full","common"):
        for direction in ("false_negative","false_positive"):
            check(held["thirring"][label][direction]==table("launch-score")["thirring"][label][direction],
                  (label,direction))
    current = result["launch"]["diagnostics"]["critical"]
    for r,s in zip(current,table("crossings")["critical"],strict=True):
        check(all(r[k]==s[k] for k in ("pair","peak","above","model_peak","by_mesh")),"critical")
    graph = main("all_pairs.py")
    for row in graph["counts"]:
        match = [r for r in held["thirring"]["labels"][2] if r["width"]==2 and
                 r["mode"]=="history" and r["z"]==row["z"]]
        check(len(match)==1 and match[0]["count"]==row["field"],"cross-check graph")
    evidence("tables",dict(graph=graph,checks=len(seen)))


def check_synthetic():
    # Exercise the full pending comparison using identical synthetic inputs.
    sample = np.zeros((len(t.TIMES),5,len(t.SITES)))
    sample[:,0,:] = sample[:,1,:] = sample[:,-1,:] = .125
    turns = [dict(t=h,charge=0.,edge=0.,symmetry=0.) for h in (400,800,1600,2720)]
    rows = [dict(index=i,setting=k,guards=turns,phase=t.PHASES[i],samples=sample) for i,k in t.CASES]
    out = t.compare(rows)
    check(not out["flags"] and len(out["findings"])==37 and
          all(r["full"]==0 and r["closure"]==0 for r in out["findings"]),"equal inputs")
    evidence("controls",dict(cases=len(rows),outputs=len(out["findings"])))


if __name__=="__main__":
    check_replay()
    check_synthetic()
    verdict("pass")
