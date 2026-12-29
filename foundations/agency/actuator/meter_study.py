"""Vary chance of a return, its accuracy and the number of chances."""
from fractions import Fraction as F
from .batch import plain, submit, tests
from .meter import free, LEVELS

PARTS = [str(j)+str(r) for j in LEVELS for r in (7,8)]


def evaluate(k):
    if k=="tests":
        return tests("foundations.agency.actuator.test_meter","foundations.agency.actuator.test_line")
    return plain(dict(flags=[],rows={n:free(n,*map(int,k)) for n in range(1,13)}))


def review(rows):
    out = {}
    for key in ("available","fixed","least","most"):
        data = [(F(z["signed"])-F(z[key]),int(n),k)
                for k in PARTS for n,z in rows[k]["rows"].items()]
        out[key] = dict(positive=sum(g>0 for g,n,k in data),peak=max(data),
                        first=min((n,k) for g,n,k in data if g>0) if max(data)[0]>0 else None)
    return plain(dict(flags=[],tests=rows["tests"]["tests"],report=out))


if __name__=="__main__":
    submit("motorpick",PARTS,["test_line.py","meter.py","test_meter.py"],evaluate,review)
