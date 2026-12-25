"""Prediction from the archived single-contact matrices, before wiring a relay."""
import json
from pathlib import Path
from math import cos, sqrt, pi
from scipy.integrate import quad
from scipy.optimize import brentq
from . import weather, isolation_bounds as flight
from ..reflector.batch import run, tests

HERE = Path(__file__).parent
FILES = [HERE/p for p in ("observer-reuse.json","reuse-supply-protocol.md",
    "reuse-supply-push.json","test_relay.py","weather.py","isolation_bounds.py","alignment.py")]
PARTS = ["tests","alias"]+[f"input-{i}" for i in range(19)]


def predict(n):
    u = json.loads((HERE/"observer-reuse.json").read_bytes())["results"][f"read-{n}"]["U"]
    b2 = u[1][0]**2
    inputs = [2*b2**j for j in range(17)]
    actions = [a*u[2][0]**2 for a in inputs[:-1]]
    outgoing = [a*u[0][0]**2 for a in inputs[:-1]]
    balance = abs(sum(outgoing)+sum(actions)+inputs[-1]-2)
    first = next((i+1 for i,a in enumerate(actions) if a<1/24),None) if n in (0,18) else None
    flags = [] if balance<1.e-9 and min(abs(2*a/3-1/36) for a in actions)>1.e-5 else ["budget"]
    return dict(b2=b2,inputs=inputs,actions=actions,spent=outgoing,balance=balance,
                first_miss=first,launches=[i+1 for i,a in enumerate(actions) if a>1/24],flags=flags)


def match():
    x,y = flight.lag(0),flight.lag(1)
    def drift(e):
        m = 36*pi*sqrt(2)*e
        return weather.lag(m)+weather.lag(-m)
    eps = brentq(lambda e:y+5*drift(e)-x,0.,.001,xtol=1.e-17)
    m = 36*pi*sqrt(2)*eps
    def lag(p):
        return quad(lambda r: 1/sqrt(1-p*cos(pi*r/2)**2)-1,0.,1.,epsabs=1.e-14)[0]
    z = y+5*(lag(m)+lag(-m))
    ok = 0<eps<.001 and abs(z-x)<1.e-10
    return dict(seed=eps,positions=[x,z],above=y+5*drift(.001),flags=[] if ok else ["collision"])


def evaluate(part):
    if part=="tests":
        return tests(__package__+".test_relay")
    return match() if part=="alias" else predict(int(part.split("-")[1]))


def review(rows):
    return dict(miss=rows["input-0"]["first_miss"],seed=rows["alias"]["seed"],
                flags=[p for p,v in rows.items() if v["flags"]])


if __name__=="__main__":
    run("observer-relay",PARTS,FILES,evaluate,review)
