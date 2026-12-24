"""Submit the frozen angular-target ladder, detector controls and joint reductions."""

from concurrent.futures import ThreadPoolExecutor
import json
from pathlib import Path
import sys
from .backward_ladder import LEVELS, GROUPS, COUNT, LOW, HIGH, LAW
from .client import Client
from .data import save


def submit(revision,path):
    detectors=json.loads(Path("repo/continuity/matrix-exchange-runs.json").read_bytes())["groups"]["matrix-detectors"]["jobs"]
    direct=json.loads(Path("repo/continuity/hydrogen-beam-replay.json").read_bytes())["brain_direct"]["jobs"]
    receipt=json.loads(path.read_bytes()) if path.exists() else dict(revision=revision,jobs={})
    if receipt["revision"]!=revision:
        raise ValueError("Wrong launch revision")
    jobs=receipt["jobs"]
    def stage(specs):
        def post(t):
            name,recipe,params,after=t
            result=Client().json("/api/runs",dict(recipe=recipe,revision=revision,parameters=params,
                                  after=after,key=f"backlad-{revision}-{name}"))
            return name,result["id"]
        with ThreadPoolExecutor(max_workers=5) as pool:
            for name,run in pool.map(post,[s for s in specs if s[0] not in jobs]):
                jobs[name]=run
                save(path,receipt)
    for e in ("54.4","50"):
        for m in LEVELS:
            p=dict(model=m,energy=e)
            specs=[(f"{m}-{e}-j{j}",LOW,dict(p,j=j),[]) for j in range(3)]
            specs.extend((f"{m}-{e}-b{b}",HIGH[0] if group[0]<=32 else HIGH[1],dict(p,block=b),[])
                         for b,group in enumerate(GROUPS))
            stage(specs)
            after=[jobs[k] for k,_,_,_ in specs]+[detectors[f"matrix-det-34-{e}"]]
            if m in ("34","angular"):
                after.extend(direct[f"{m}-{e}-{law}-score"] for law in LAW)
            stage([(f"{m}-{e}-read",COUNT,p,after)])
        stage([(f"summary-{e}","hydrogen-ladder-summary",dict(energy=e),[jobs[f"{m}-{e}-read"] for m in LEVELS])])


if __name__=="__main__":
    submit(sys.argv[1],Path(sys.argv[2]))
