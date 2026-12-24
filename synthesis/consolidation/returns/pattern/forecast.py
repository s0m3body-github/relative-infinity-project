"""Freeze a bounded prediction from the initial field only."""
from itertools import product
from pathlib import Path
from rip_queue.data import sha
from rip_queue.science import evidence, verdict
from ...shear.summarize import collect
from . import moving_zeros as z

GRID = dict(separation=["11","15"],phase=["3","11","19","27","0","16"],scan=["16","32"])
LIMITS = dict(speed=.005,Q=.05,frequency=.002,mesh_speed=.002,mesh_Q=.02,
              mesh_frequency=.001,min_Q=.25,max_speed=.37,charge_window=32,
              max_rms=16.,max_Q_change=.05,max_fit_error=2.5)


def select(first,last):
    def order(row):
        return sorted(row["roots"],key=lambda w:(round(w["velocity"],6),w["angle"]))
    a,b = order(first),order(last)
    flags = []
    if any(v["issues"] or v["winding"]!=len(v["roots"]) for v in (first,last)):
        flags.append("unresolved cell")
    if len(a)!=len(b) or any(max(abs(r[k]-s[k]) for k in ("angle","rapidity"))>1.e-5
                              for r,s in zip(a,b)):
        flags.append("different grids")
    if any(not any(abs(r["velocity"]+s["velocity"])<1.e-5 and abs(r["Q"]-s["Q"])<1.e-5
                   for s in b) for r in b):
        flags.append("symmetry")
    predicted = [r for r in b if r["Q"]>=LIMITS["min_Q"] and abs(r["velocity"])<=LIMITS["max_speed"]]
    return dict(count=len(predicted),predicted=predicted,flags=flags,all_roots=b,
                coarse=first,fine=last)


def evaluate():
    source = z.archive()
    rows,hashes = collect("recurring-forecast-run",GRID,lambda r:r["inputs"]==source)
    groups = {sep+"/"+j:select(rows[sep,j,"16"],rows[sep,j,"32"])
              for sep,j in product(GRID["separation"],GRID["phase"])}
    return dict(code=sha(Path(__file__)),archive=source,inputs=hashes,limits=LIMITS,groups=groups,
                flags={k:v["flags"] for k,v in groups.items() if v["flags"]})


if __name__=="__main__":
    evidence("summary",evaluate())
    verdict("diagnostic")
