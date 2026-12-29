"""Optimal timing with uncertain propagation and a counterexample to extension."""
from itertools import product
from ..batch import submit,tests
from .ports import aligned
from .search import search,ambiguous,impossible,same_right,CLASSES

PARTS = [str(d)+"-"+str(k)+"-"+str(i) for d,k,i in
         product(range(2,6),range(2,6),range(3))]


def evaluate(k):
    if k=="tests":
        return tests("foundations.agency.shared.lag.test_search")
    d,extra,first = map(int,k.split("-"))
    result = search(d,d+extra,first)
    if extra==2 and result["wins"]:
        raise ArithmeticError("claimed lower bound")
    # Distribute every ordered pair of distinct full gates with equal right outputs.
    pairs = [(f,g) for f,g in product(aligned(),repeat=2) if f!=g and same_right(f,g)]
    f,g = pairs[PARTS.index(k)]
    if not impossible(f,g,1,2,10):
        raise ArithmeticError("larger class")
    fixed = 0
    for word in product(range(3),repeat=5):
        if not ambiguous(CLASSES[first],CLASSES[3],word,1,d):
            raise ArithmeticError("fixed strategy")
        fixed += 1
    return dict(flags=[],bound=d,horizon=d+extra,first=first,fixed=fixed,**result)


def review(rows):
    report = {}
    flags = []
    for d in range(2,6):
        group = [rows[k] for k in PARTS if rows[k]["bound"]==d]
        winners = [v for v in group if v["wins"]]
        if not winners:
            flags.append("increase horizon for "+str(d))
            continue
        best = min(v["horizon"] for v in winners)
        report[str(d)] = dict(deadline=best,sizes=[
            [v["first"],v["nodes"],v["replays"]] for v in winners if v["horizon"]==best])
    return dict(flags=flags,tests=rows["tests"]["tests"],best=report,
                different_laws_same_right=len(PARTS),paths=sum(rows[k]["replays"] for k in PARTS))


if __name__=="__main__":
    submit("lagsearch",PARTS,["lag/"+s for s in ("__init__.py","protocol.md",
           "challenge.md","ports.py","delay.py","search.py","test_search.py")],evaluate,review)
