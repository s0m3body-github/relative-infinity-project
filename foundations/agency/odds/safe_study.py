"""Use the published one-lifetime grid. Test the entire coupling class."""
from fractions import Fraction as F
from pathlib import Path
import json
from .batch import plain, submit, tests
from .safe import protect

PARTS = list(map(str,range(97)))
OLD = json.loads((Path(__file__).parent/"issued"/"oddssafe.json").read_text())["results"]


def evaluate(k):
    if k == "tests":
        return tests("foundations.agency.odds.test_safe", "foundations.agency.odds.test_prior")
    x,y = protect(int(k),False), protect(int(k),True)
    row = plain(dict(flags=x["flags"]+y["flags"],full=x,mortal=y))
    for arm in ("full","mortal"):
        if any(row[arm][j] != v for j,v in OLD[k][arm].items() if j != "flags"):
            row["flags"].append("changed result")
    return row


def review(rows):
    flags = [k for k in PARTS if rows[k]["flags"]]
    report = {}
    for tag in ("full","mortal"):
        selected = {}
        last = F(0)
        for k in PARTS:
            z = rows[k][tag]
            if F(z["d"]) < last:
                flags.append(k)
            last = F(z["d"])
            if k in ("0","1","2","4","8","16","32","64","96"):
                selected[k] = [float(last),float(F(z["risk"]["1"][0])),float(F(z["extreme"]))]
        report[tag] = selected
    return dict(flags=flags,tests=rows["tests"]["tests"],report=report)


if __name__ == "__main__":
    submit("oddssafe",PARTS,["safe-plan.md","safe.py","test_safe.py","test_prior.py",
           "oddsprior.json","issued/oddssafe.json","issued/safe.py.txt",
           "issued/safe_study.py.txt","issued/test_safe.py.txt"],evaluate,review)
