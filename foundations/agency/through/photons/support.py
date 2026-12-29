"""Canonical finite-support check. Preserve raw and uncertainty-adjusted comparisons."""
from collections import defaultdict
from functools import lru_cache
from .gate import aperture
from .overlap import count_curve
from .endpoint import outside
from .choice import limits
from .single import switched
from .trials import flashes,GROUPS


def check(value,lo,direct,cdf):
    a,b = outside(value,direct),outside(lo,direct)
    return a,b,a!=outside(value,cdf) or b!=outside(lo,cdf)


@lru_cache(maxsize=4096)
def both(a,b):
    return count_curve(a,b)[-1][0],switched(a,b)


def score(points,scale):
    raw = rejected = disagreement = perfect = 0
    for low,high,delta,lower in points:
        r,e,d = check(delta,lower,*both(high*scale,low*scale))
        raw += r
        perfect += abs(delta)==1
        rejected += e
        disagreement += d
    return dict(total=len(points),perfect=perfect,raw=raw,excluded=rejected,disagree=disagreement)


def retinal(data):
    full,weighted,_ = aperture()
    summary = {}
    for i,kind in enumerate(("primary","rate","all","all_rate")):
        points = []
        for obj in data:
            levels = obj["reports"][i]["levels"]
            for hi in levels[1:]:
                lo = levels[0]
                for j in (2,3):
                    gap = (hi[j]*lo[1]-lo[j]*hi[1])/(hi[1]*lo[1])
                    points.append((lo[0],hi[0],gap,limits(gap,lo[1],hi[1],768)))
        summary[kind] = [score(points,c) for c in (full,weighted)]
    return summary


def human(folder):
    groups = defaultdict(list)
    for i in range(len(GROUPS)):
        z = flashes(i,folder)
        for r in z["rows"]:
            a,b = r["low"],r["high"]
            if a!=b:
                groups[z["task"]].append((a,b,r["gap"],limits(r["gap"],r["first"],r["second"],196)))
    return groups
