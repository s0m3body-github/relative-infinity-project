"""Numerical contact and curvature comparison. Requires SciPy."""
from pathlib import Path
import json
from scipy.optimize import brentq
from curvature import ensure


def contacts(a,h,z):
    from math import sin, cos, cosh, sinh, tan, tanh, atan, log
    k = sin(a)*cosh(h)
    def f(x):
        return atan(tan(a/2)*tanh(k*x))
    def W(x):
        return 5/3*(f(x+12)-f(x-12))
    def F(x):
        return k*sin(a)/(cosh(2*k*x)+cos(a))
    def g(x):
        return 5/3*(F(x-12)-F(x+12))
    def K(x):
        def term(y):
            return sinh(2*k*y)/(cosh(2*k*y)+cos(a))
        return 2*k*(1/tanh(2*k*x)-term(x-12)-term(x+12))
    def right(r):
        return brentq(lambda p:W(r)-W(p)-.02,r,36,xtol=1e-13)
    def test(r):
        p = right(r)
        return (r-z)*g(r)-(p-z)*g(p)
    r = brentq(test,11,16,xtol=1e-13)
    p = right(r)
    x,y = r-z,p-z
    q = y/x
    length = log(q)
    curvature = ((1/x-1/y)/length)**2*(2/length-(q+1)/(q-1)+1/(x*(K(r)-q*K(p))))
    return 1/length,curvature,r,p


def probe(row,ref):
    ensure(row["j"]==ref["j"],"grid")
    def at(z):
        return contacts(row["a"],row["h"],z)
    s = row["shift"]
    rates = [at(z)[0] for z in (-s,0.,s)]
    error = max(abs(x-ref[name]) for x,name in zip(rates,("slower","aligned","faster")))
    trials = []
    for z in (-6.9,-s,-2.,0.,2.,s,6.9):
        A,C,r,p = at(z)
        def approx(d):
            return (at(z-d)[0]+at(z+d)[0]-2*A)/d**2
        coarse,fine = approx(.08),approx(.04)
        trials.append(dict(z=z,curvature=C,coarse=coarse,fine=fine,r=r,p=p,
                           disagreement=abs((4*fine-coarse)/3-C)))
    return dict(j=row["j"],error=error,ratio=(rates[0]+rates[2])/rates[1],trials=trials)


if __name__ == "__main__":
    data = Path(__file__).parent/"data"
    rows = [r for r in json.loads((data/"outgoing.json").read_text())["rows"] if 13<r["j"]<15]
    original = json.loads((data/"dilation-probes.json").read_text())["rows"]
    print(json.dumps(dict(rows=[probe(r,c) for r,c in zip(rows,original,strict=True)])))
