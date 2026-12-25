"""A reduced comparison on the entire probe encounter, including both wings."""
from math import cos, sin, sqrt, pi
from pathlib import Path
import numpy as np
from scipy.integrate import solve_ivp
from ..reflector.batch import run, tests
from . import isolation_bounds as flight

HERE = Path(__file__).parent
FILES = [HERE/p for p in ("test_reuse.py","reuse-protocol.md","reuse-push.json",
                           "isolation_bounds.py","alignment.py")]
PREDICTED = [.05944,2.60577,1.90448,2.01656,1.99718,2.00048]
MODES = ("dark","reverse","perfect","flip","low","high","alternate")
PARTS = ["tests"]+[f"read-{i}" for i in range(19)]+[
    f"{mode}-{n}" for mode in MODES for n in (0,1,9,17)]


def contact(d, v=1/3):
    """Propagate a basis through both compact contacts. x is distance from launch crossing."""
    def rate(x):
        return pi/(2*v)*cos(pi*x/2)**2 if abs(x)<1 else 0.
    def rhs(x, flat):
        s,h,c = flat.reshape(3,3)
        p,q = rate(1-d-x),rate(1-d+x)
        return np.array([-p*h,p*s-q*c,q*h]).ravel()
    points = sorted(set((-d,2-d,d-2,d)))
    y = np.eye(3).ravel()
    for start, stop in zip(points,points[1:]):
        z = solve_ivp(rhs,(start,stop),y,method="DOP853",rtol=2.e-13,atol=2.e-15,
                      max_step=.045)
        if not z.success:
            raise ArithmeticError(z.message)
        y = z.y[:,-1]
    return y.reshape(3,3)


def feed(mode,j):
    return sqrt(2.)*(0 if mode=="dark" and j==1 else
                     -1 if mode=="reverse" and j%2 else 1)


def speed(mode,j):
    if mode=="alternate":
        return .997 if j%2==0 else 1.003
    return {"perfect":1.,"low":.997,"high":1.003,"flip":.5}.get(mode)


def sequence(u,mode,count):
    h = 0.
    history = []
    for j in range(count):
        source, v = feed(mode,j), speed(mode,j)
        out,held,c = map(float,u @ (source,h,0.))
        angle = pi/(2*v) if v else 0.
        residual, spent = held*cos(angle),held*sin(angle)
        budget = out*out+spent*spent+residual*residual+c*c-source*source-h*h
        history.append(dict(source=source,start=h,out=out,held=held,collector=c,
                            action=c*c,spent=spent,residual=residual,budget=budget))
        h = residual
    return history


def evaluate(part):
    if part=="tests":
        return tests(__package__+".test_reuse")
    mode,n = part.split("-")
    n = int(n)
    d = flight.lag(n)
    u = contact(d)
    a,b,r = float(u[2,0]),float(u[1,0]),float(u[1,1])
    pu = u[::-1]
    hist = sequence(u,mode,64)
    first = hist[0]["action"]
    errors = dict(orthogonal=float(np.max(abs(u.T@u-np.eye(3)))),
                  symmetric=float(np.max(abs(pu-pu.T))),
                  trace=abs(float(np.trace(pu))-1),identity=abs(b*b-(1-a)*(1-r)),
                  overlap=abs(first-flight.overlap(d,1/3)),
                  budget=max(abs(z["budget"]) for z in hist))
    if mode=="read":
        errors["recurrence"] = max(abs(z["collector"]-sqrt(2)*(1-(1-a)*r**i))
                                   for i,z in enumerate(hist))
    flags = [name for name,e in errors.items() if not e<1.e-8]
    if mode=="read" and n in (0,9,18):
        want = [0.]+[2.]*5 if n==9 else PREDICTED
        if max(abs(j["action"]-w) for j,w in zip(hist,want))>=1.e-4:
            flags.append("forecast")
    if mode in ("perfect","low","high","alternate") and any(
            (j["action"]>1/24)!=(n==0) for j in hist):
        flags.append("wrong target")
    if mode in ("dark","flip") and n==9 and abs(hist[1]["action"]-2)>1.e-8:
        flags.append("retained excitation")
    return dict(d=d,U=u.tolist(),history=hist[:6],last=hist[-1],
                max_remaining=max(abs(h["residual"]) for h in hist),
                errors=errors,flags=flags)


def review(rows):
    nominal = [rows[f"read-{n}"] for n in range(18)]
    return dict(moving=[[i for i,row in enumerate(nominal) if row["history"][j]["action"]>1/24]
                        for j in range(6)],
                recurrence=max(z["errors"]["recurrence"] for z in nominal),
                worst_error=max(max(z["errors"].values()) for name,z in rows.items() if name!="tests"),
                largest_abs_r=max(abs(z["U"][1][1]) for z in nominal),
                final_gap=max(abs(z["last"]["action"]-2) for z in nominal),flags=[])


if __name__=="__main__":
    run("observer-reuse",PARTS,FILES,evaluate,review)
