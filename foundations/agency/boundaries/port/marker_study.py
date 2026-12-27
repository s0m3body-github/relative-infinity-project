"""Verify the finite preparation bound in either direction of travel."""
from pathlib import Path
from . import marker
from synthesis.consolidation.world.relational.reflector.batch import run, tests

D = Path(__file__).parent
NAME = "agency-marker"
FILES = [*(D / p for p in ("marker-protocol.md","marker.py","test_marker.py","watch.py",
                            "learn.py","learn_study.py","wire.py","watch.json")),
         f"rip_queue/studies/{NAME}.json",f"rip_queue/recipes/{NAME}-run.json",
         f"rip_queue/recipes/{NAME}-score.json"]
CAPS = (32,48,64,96,128,192,256,384,512,768,1024)
RISKS = (4,16,64)
PARTS = ["tests",*(f"{k}-{h}-{r}" for h in CAPS for r in RISKS for k in ("arms","through"))]


def evaluate(part):
    if part=="tests":
        return tests(__package__+".test_marker")
    kind,h,r = part.split("-")
    return marker.trial(kind,int(h),int(r))


def review(rows):
    if set(rows)!=set(PARTS):
        raise ValueError("Incomplete controls")
    flags = [p for p,row in rows.items() if row["flags"]]
    groups = []
    for h in CAPS:
        for r in RISKS:
            a,b = (rows[f"{kind}-{h}-{r}"] for kind in ("arms","through"))
            if (dict(a,kind="through")!=b or a["mistakes"]!=a["slots"] or
                    a["fewer"]!=a["slots"] or a["low"]>a["bits"]):
                flags.append([h,r])
            groups.append(a)
    return dict(flags=flags,tests=rows["tests"]["tests"],cases=len(groups),
                exact=sum(x["low"]==x["bits"] for x in groups),
                unresolved=[[x[k] for k in ("h","r","low","bits")]
                            for x in groups if x["low"]!=x["bits"]],
                trials=2*sum(x["seeds"] for x in groups),
                mistakes=2*sum(x["mistakes"] for x in groups))


if __name__=="__main__":
    run(NAME, PARTS, FILES, evaluate, review)
