"""Directional shift from matched opposite generator coefficients."""
from math import cos, sin, sqrt, pi, fsum
from pathlib import Path
from scipy.integrate import quad
from scipy.special import ellipk
from . import isolation_bounds as flight
from ..reflector.batch import run, tests

HERE = Path(__file__).parent
FILES = [HERE/p for p in ("test_weather.py","reuse-protocol.md","reuse-push.json",
                           "isolation_bounds.py","alignment.py")]
MODES = ("right","left","real","mirror","reorder")
PARTS = ["tests"]+[f"seed-{j}" for j in range(9)]+[
    f"{mode}-{n}" for mode in MODES for n in range(6)]


def kicks(mode,n):
    if mode not in MODES:
        raise ValueError(mode)
    phases = {"real":(1.,-1.),"reorder":(-1j,1j)}.get(mode,(1j,-1j))
    dirs = {"left":(-1,),"mirror":(1,-1)}.get(mode,(1,))
    return [(direction,z) for direction in dirs for z in phases]*n


def lag(m):
    return float(2*ellipk(m)/pi-1)


def seed(j):
    eps = .001*2**(-j)
    m = 36*pi*sqrt(2)*eps
    def integrate(p):
        return quad(lambda r: 1/sqrt(1-p*cos(pi*r/2)**2)-1,0.,1.,
                    epsabs=2.e-15,epsrel=5.e-14)[0]
    term = 1.
    terms = []
    for i in range(1,41):
        term *= m*((2*i-1)/(2*i))**2
        if not i%2:
            terms.append(2*term)
    pair = fsum(terms)
    error = max(abs(integrate(p)-lag(p)) for p in (m,-m))
    flags = []
    if not (error<1.e-12 and abs(pair-lag(m)-lag(-m))<1.e-12 and pair>0):
        flags.append("scattering")
    if j==0 and max(abs(x-y) for x,y in zip((m,lag(m),lag(-m),pair),
               (.15994379,.04403925,-.03674471,.00729454)))>=1.e-7:
        flags.append("forecast")
    return dict(seed=eps,m=m,plus=lag(m),minus=lag(-m),pair=pair,
                leading_ratio=pair/(9*m*m/32),quadrature_error=error,flags=flags)


def trial(mode,n):
    shifts = [s*lag(36*pi*sqrt(2)*.001*z.imag) for s,z in kicks(mode,n)]
    d = flight.lag(1)+fsum(shifts)
    action = float(flight.overlap(d,1/3))
    moving = action>1/24
    want = {0:False,1:False,4:True,5:True}.get(n) if mode in ("right","reorder") else False
    flags = ["forecast"] if want is not None and want!=moving else []
    return dict(d=d,shifts=shifts,action=action,moving=moving,flags=flags)


def evaluate(part):
    if part=="tests":
        return tests(__package__+".test_weather")
    mode,n = part.split("-")
    return seed(int(n)) if mode=="seed" else trial(mode,int(n))


def review(rows):
    moving = {mode:[n for n in range(6) if rows[f"{mode}-{n}"]["moving"]] for mode in MODES}
    slopes = [rows[f"seed-{i}"]["pair"]/rows[f"seed-{i+1}"]["pair"] for i in range(8)]
    return dict(moving=moving,halving=slopes,flags=[] if abs(slopes[-1]-4)<1.e-5 else ["power"])


if __name__=="__main__":
    run("observer-weather",PARTS,FILES,evaluate,review)
