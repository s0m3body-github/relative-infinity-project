"""Test the old angular rule on the new adjoint-square family."""
from fractions import Fraction as F
from math import sqrt
from pathlib import Path
import unittest
from rip_queue.data import sha
from rip_queue.science import evidence, verdict
from . import links


def moments(a):
    t = dict.fromkeys(("sum","length","angular","spatial","sixth_a","sixth_b"),F(0))
    for (x,y,z),c in links.stencil(a).items():
        s = x*x+y*y+z*z
        if not s:
            continue
        w = s*c/6
        delta = F(x**4-3*x*x*y*y,s**2)
        t["sum"] += w
        t["length"] += w*s
        t["angular"] += w*delta
        t["spatial"] += w*s*delta
        t["sixth_a"] += w*F(x**6-5*x**4*y*y,s)
        t["sixth_b"] += w*F(x**4*y*y-3*x*x*y*y*z*z,s)
    return t


def poly():
    l,c,r = (moments(F(i))["angular"] for i in (-1,0,1))
    return c,(r-l)/2,(r+l)/2-c


def value(p,a):
    return p[0]+a*(p[1]+a*p[2])


def roots():
    c,b,a = poly()
    roots = [float(-c/b)] if not a else [(-float(b)+s*sqrt(b*b-4*a*c))/(2*float(a))
                                         for s in (-1,1)]
    out = []
    for alpha in sorted(roots):
        beta = alpha+1/24
        z = moments(alpha)
        stencil = links.stencil(alpha)
        low = 1-4*max(0,alpha)-8*max(0,beta)
        minimum = min(v for k,v in stencil.items() if any(k))
        clock = z["length"]/3
        bound = 40/3*4*(7/6)**3/27 if beta>0 and low>0 else None
        allow = minimum>=0 and low>0 and clock>0 and bound<4
        out.append(dict(z,alpha=alpha,beta=beta,smallest_bond=minimum,smallest_factor=low,
                        clock=clock,clock_bound=bound,admissible=allow,
                        stencil={str(k):w for k,w in stencil.items() if k[0]>=k[1]>=k[2]>=0}))
    return out


if __name__=="__main__":
    files = ("links.py","directions.py","test_directions.py","directions.md")
    sources = {k:sha(Path(__file__).parent/k) for k in files}
    tests = unittest.defaultTestLoader.loadTestsFromName(__package__+".test_directions")
    z = unittest.TextTestRunner().run(tests)
    evidence("summary",dict(sources=sources,tests=z.testsRun,ok=z.wasSuccessful(),roots=roots(),
                            polynomial=list(map(str,poly())),
                            previous={k:str(v) for k,v in moments(F(1,120)).items()}))
    verdict("diagnostic" if z.wasSuccessful() else "gap")
