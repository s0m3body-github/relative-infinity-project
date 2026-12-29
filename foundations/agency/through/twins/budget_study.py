"""Numerical threshold design, unrestricted leakage epochs and two source classes."""
from .batch import submit,tests
from .budget import study

PARTS = [str(n) for n in range(32)]


def evaluate(k):
    if k=="tests":
        return tests("foundations.agency.through.twins.test_budget")
    return study(int(k))


def review(rows):
    v = [rows[k] for k in PARTS]
    data = [u for k in v for u in k["rows"]]
    return dict(flags=[] if len(data)==1024 else ["coverage"],tests=rows["tests"]["tests"],
                cases=len(data),unreachable=sum(row["plan"] is None for row in data),
                gap=max(row["gap"] for row in v),
                ideal=[[r["target"],r["quantum"],r["plan"]] for r in data if
                       r["leak"]==r["loss"]==0 and r["v"]==1])


if __name__=="__main__":
    submit("twinbudget",PARTS,["budget.md","budget.py","test_budget.py","twinmark.json"],
           evaluate,review)
