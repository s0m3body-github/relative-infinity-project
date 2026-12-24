"""Two radial distances with no absolute normalization and free matter fraction."""
from math import log, sqrt
from pathlib import Path
import json
import unittest
from rip_queue.data import sha
from rip_queue.science import evidence, verdict
from . import standards as s

HERE = Path(__file__).parent
RADIAL = [i for i,r in enumerate(s.ROWS) if r.kind=="DH"]
I,J = min(RADIAL,key=lambda i:s.ROWS[i].z),max(RADIAL,key=lambda i:s.ROWS[i].z)
LO,HI = s.ROWS[I],s.ROWS[J]
R = (1+HI.z)/(1+LO.z)
XX,XY,YY = s.COV[I][I],s.COV[I][J],s.COV[J][J]


def support(m):
    return R**(m-1.5),R**m


def statistic(r,x,y,xx,xy,yy):
    return y-r*x,sqrt(yy-2*r*xy+r*r*xx)


def measure(r):
    return statistic(r,LO.value,HI.value,XX,XY,YY)


def band(k):
    x,y = LO.value,HI.value
    a,b,c = x*x-k*k*XX,x*y-k*k*XY,y*y-k*k*YY
    if a<=0 or c<=0:
        raise ArithmeticError("unbounded or nonpositive interval")
    root = sqrt(b*b-a*c)
    return (b-root)/a,(b+root)/a


def screen(m):
    low,high = support(m)
    if XY!=0 or min(HI.value,LO.value)<=0:
        raise ValueError("check distance to model support")
    r = min(high,max(low,HI.value/LO.value))
    delta,sigma = measure(r)
    signed = 0. if low<=HI.value/LO.value<=high else delta/sigma
    return dict(support=[low,high],nearest=r,residual=delta,sigma=sigma,signed=signed,
                min_squared=signed*signed,within_196=abs(signed)<=1.96)


def run():
    old = json.loads((HERE/"distances.json").read_bytes())
    if old["flags"] or old["covariance"]!=s.COV or old["observations"]!=[r._asdict() for r in s.ROWS]:
        raise ValueError("changed acoustic data")
    lo,hi = band(1.96)
    tests = unittest.TextTestRunner(verbosity=2).run(
        unittest.defaultTestLoader.loadTestsFromName(__package__+".test_contrast"))
    evidence("summary",dict(ok=tests.wasSuccessful(),tests=tests.testsRun,
        sources={f:sha(HERE/f) for f in ("standards.py","test_contrast.py","distances.json",
                                         "contrast.py","contrast.md")},
        low=LO._asdict(),high=HI._asdict(),covariance=[[XX,XY],[XY,YY]],redshift_ratio=R,
        ratio=HI.value/LO.value,band=[lo,hi],necessary=[log(lo)/log(R),1.5+log(hi)/log(R)],
        rows={key:screen(r["p"]) for key,r in old["runs"].items()}))
    verdict("diagnostic" if tests.wasSuccessful() else "gap")


if __name__=="__main__":
    run()
