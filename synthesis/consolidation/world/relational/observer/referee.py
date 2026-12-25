"""Cross-check the review kit using commitments, with no simulator imports in the kit."""
from .calibration import check as m
from ..reflector.batch import run, tests
from pathlib import Path
import json

HERE = Path(__file__).parent
FILES = [HERE/f for f in ("calibration/check.py","calibration/witnesses.json","test_referee.py",
    "observer-fabrication.json","observer-velocity.json","observer-catalogue.json")]
RADII = (0,20,40,45,50,100)
TIMES = (10,12,14,16,20,24)
PARTS = ["tests","tight"]+[f"{q}-{t}-{k}" for q in m.SIZES for t in m.TIMES for k in (0,1)]+[
    f"bank-{r}-{t}" for r in RADII for t in TIMES]


def evaluate(part):
    if part=="tests":
        return tests(__package__+".test_referee")
    if part=="tight":
        return dict(**m.tight(),flags=[])
    if part.startswith("bank"):
        _,r,t = part.split("-")
        case = m.hardware(int(r),int(t))
        return dict(**case,flags=[] if case["settled"]==(int(r)<=45) else ["hardware"])
    q,t,k = map(int,part.split("-"))
    count = m.certificate(q,t,k)
    ref = json.loads((HERE/"observer-velocity.json").read_bytes())["results"][part]
    return dict(count=count,**m.counts(q),flags=[] if ref["count"]==count else ["count"])


def review(rows):
    early = [[int(rows[f"bank-{r}-{t}"]["early"]) for t in TIMES] for r in RADII]
    table = {q:[[rows[f"{q}-{t}-{k}"]["count"] for t in m.TIMES] for k in (0,1)] for q in m.SIZES}
    old = json.loads((HERE/"observer-fabrication.json").read_bytes())["audit"]["table"]
    keys = [(i,j) for i,col in enumerate(old) for j,a in enumerate(col["guaranteed"])
            if a!="open" and int(a=="yes")!=early[i][j]]
    return dict(table=table,hardware=early,times=TIMES,tenths=RADII,flags=keys)


if __name__=="__main__":
    run("observer-referee",PARTS,FILES,evaluate,review)
