"""Check every minimax improvement in an independent forward pass on local states."""
from fractions import Fraction as F
import json
from pathlib import Path

from .batch import plain, submit, tests
from .guard import protect
from .table import install, OLD, ADMIT, BENEFIT

PARTS = sorted(k for k in OLD if k.startswith("1"))
ISSUED = json.loads((Path(__file__).parent/"issued"/"oddstable.json").read_text())


def largest(records):
    return max((F(z["gain"]),k) for k,z in records.items())


def evaluate(k):
    if k == "tests":
        return tests("foundations.agency.odds.test_table",
                     "foundations.agency.odds.test_cut")
    keep = (("1002","41"),("1007","12"),("1017","12"))
    records = {key:install(k,key,(k,key) in keep) for key,z in OLD[k]["records"].items()
               if F(z["adaptive"]) < F(z["blind"])}
    if plain(records) != ISSUED["results"][k]["records"]:
        raise ArithmeticError("issued policy changed")
    protected = {key:protect(k,key,z) for key,z in records.items()}
    return plain(dict(flags=[],records=records,guards=protected))


def review(rows):
    flags = [k for k in PARTS if rows[k]["flags"]]
    all_z = {k+t:z for k in PARTS for t,z in rows[k]["records"].items()}
    if not all_z:
        raise ArithmeticError("no table")
    bounds = [(F(z["cut"]),k) for k,z in all_z.items() if z["cut"] is not None]
    def pick(cond):
        return sum(cond(z) for z in all_z.values())
    guards = {k+t:z for k in PARTS for t,z in rows[k]["guards"].items()}
    safe = {k:z for k,z in guards.items() if z["protected"]}
    maximum, key = largest(all_z)
    return plain(dict(flags=flags,tests=rows["tests"]["tests"],cases=len(all_z),
        worst=max(bounds),best=min(bounds), maximum=(ADMIT**2*BENEFIT*maximum,key),
        gain=maximum, protected=len(safe), missed=sorted(set(all_z)-set(safe)),
        slope={tag:sorted(set(v["z"] for k,v in safe.items() if k[2]==tag)) for tag in "01"},
        extremes=[op((F(z["weight"]),k) for k,z in safe.items()) if safe else None
                  for op in (min,max)],
        repeat=pick(lambda z:z["more"]), redrawn_loses=sum(x>0 for x,k in bounds),
        redrawn_better=sum(x<0 for x,k in bounds), coupled=len(bounds),
        both_better=pick(lambda z:min(map(F,z["survival"]))>0),
        both_worse=pick(lambda z:max(map(F,z["survival"]))<0),
        interior=pick(lambda z:0<F(z["weights"][0])<1)))


if __name__ == "__main__":
    submit("oddstable",PARTS,["body-plan.md","replay-plan.md","finance.py","cut.py",
           "guard-plan.md","guard.py","issued/oddstable.json","issued/table_study.py.txt",
           "issued/test_table.py.txt",
           "oddsbody.json","oddsbit.json","table.py","test_table.py","test_cut.py",
           "../receipts/lottery.py","../receipts/front.py","../receipts/front_study.py",
           "../receipts/sides.py"],evaluate,review)
