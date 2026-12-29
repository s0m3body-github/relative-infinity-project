"""Convex mixtures and binary channels for both endpoints."""
from .batch import submit,tests
from .core import inspect,price

PARTS = [str(n) for n in range(33)]


def evaluate(k):
    if k=="tests":
        return tests("foundations.agency.through.twins.test_core")
    return inspect(int(k))


def review(rows):
    v = [rows[k] for k in PARTS]
    totals = {key:sum(r[key] for r in v) for key in ("mixes","choices","extrema")}
    return dict(flags=[],tests=rows["tests"]["tests"],gap=max(r["gap"] for r in v),
                example=rows["16"]["example"],ceiling=[
                    [d,*price(8**.5,d),*price(8**.5,d,"quantum")]
                    for d in (0.,.01,.05,.1,.2,.25,.5)],**totals)


if __name__=="__main__":
    submit("twincore",PARTS,["core.py","test_core.py","forecast.md"],evaluate,review)
