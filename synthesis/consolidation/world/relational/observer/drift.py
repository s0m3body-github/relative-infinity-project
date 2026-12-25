"""Constant detuning of a moving reference. Never prescribe its motion in contact."""
from math import cos, sin, pi
from pathlib import Path
import numpy as np
from scipy.integrate import solve_ivp
from simulator import observer_register as law
from simulator.observation import project, World
from ..reflector.batch import run, tests
from . import decision, phase

HERE = Path(__file__).parent
FILES = phase.FILES+[HERE/"phase.py",HERE/"test_drift.py"]
PARTS = {f"{d}-{w}-{n}":(n,d/1000.,w) for d in (-1,1,10) for w in (0,128,1024)
         for n in (0,1,9,10,17)}


def relative(t,state,delta):
    """Independent pair reduction. r is blank position minus reference position."""
    r,p,c,s,j = state
    w = cos(pi*r/2)**2 if abs(r)<1 else 0.
    gradient = -pi/2*sin(pi*r) if abs(r)<1 else 0.
    return (2*p,-pi/2*gradient*j,-pi*w*s,pi*w*c+delta*j,-delta*s)


def encounter(n,delta,centre):
    # At contact entry r=-1. Free phase is counted from initialization.
    chi = delta*(centre-.5)
    u = -2*cos(n*pi/9-pi/45)
    initial = [-1.,1.,0.,u*cos(chi),-u*sin(chi)]
    sol = solve_ivp(relative,(0.,16.5),initial,args=(delta,),method="DOP853",
                    rtol=2.e-12,atol=2.e-14,max_step=.025)
    if not sol.success:
        raise ArithmeticError(sol.message)
    r,p,c,s,j = sol.y
    h = p*p+delta*(1-c/2)+pi/2*j*np.where(abs(r)<1,np.cos(pi*r/2)**2,0.)
    return dict(p=p[-1],r=r[-1],norm=1-c[-1]/2,balance=float(np.max(abs(h-h[0]))),
                radius_error=float(np.max(abs(c*c+s*s+j*j-4))))


@law.njit
def coupled(x,p,m,z,links,ref,delta,size,e0,p0):
    # Free detuning commutes with particle drift. Split symmetrically at contact.
    dt = 1./size
    rot = complex(cos(delta*dt/2),-sin(delta*dt/2))
    de,dp = 0.,0.
    for _ in range(17*size):
        z[ref,0] *= rot
        z[ref,1] *= rot
        law.advance(x,p,m,z,links,dt)
        z[ref,0] *= rot
        z[ref,1] *= rot
        norm = abs(z[ref,0])**2+abs(z[ref,1])**2
        e = law.energy(x,p,m,z,links)+delta*norm
        de = max(de,abs(e-e0)/e0)
        dp = max(dp,abs(np.sum(p)-p0))
    return de,dp


def trajectory(n,delta,wait,size):
    state,events,ref,start = phase.prepare([n],4,wait=wait)
    t,blank,_ = events[0]
    centre = (t+start)/2
    x,p,m,z,links = state
    initial = decision.amplitudes(z[ref,:2])
    # Before the first possible contact with the reference, its free phase
    # commutes with the entire rest of the flow. Integrate that phase exactly.
    _,e,p0,de,dp = decision.evolve(*state,np.array([t+2]),size,False)
    e0 = e+delta
    lock = centre-1
    x += (lock-t-2)*p/m
    z[ref,:2] *= np.exp(-1j*delta*lock)
    if x[blank]-x[ref]>=-1. or abs(x[blank]-x[0])<1.:
        raise ValueError("free interval overlaps another contact")
    de2,dp2 = coupled(*state,ref,delta,size,e0,p0)
    norm = phase.read(project(World.from_arrays(*state),ref))
    blank_norm = float(np.sum(abs(z[blank])**2))
    r = x[blank]-x[ref]
    status = "late"
    if abs(r)>1 and r*(p[blank]-p[ref])>0:
        status = "crossed" if r>0 else "reflected"
    if not np.isfinite([norm,p[blank],p[ref],de,de2,dp,dp2,r]).all():
        raise ValueError("nonfinite reference")
    return dict(size=size,centre=centre,norm=norm,physical_energy=(1+delta)*norm,
                blank_norm=blank_norm,p=p[blank],ref_p=p[ref],r=r,status=status,
                energy_error=max(de*e/e0,de2),momentum_error=max(dp,dp2),
                initial_energy=e0,momentum=p0,ref_in=initial,
                ref_out=decision.amplitudes(z[ref,:2]),blank_out=decision.amplitudes(z[blank,:2]),
                kinetic_out=float((p[blank]**2+p[ref]**2)/2))


def evaluate(part):
    if part=="tests":
        return tests(__package__+".test_drift")
    n,delta,wait = PARTS[part]
    data,comparisons = [],[]
    witness = None
    for size in (128,256,512,1024,2048,4096):
        row = trajectory(n,delta,wait,size)
        if witness is None:
            witness = encounter(n,delta,row["centre"])
        data.append(row)
        if len(data)<2:
            continue
        flags = []
        change = max(abs(row[k]-data[-2][k]) for k in ("norm","p","physical_energy","ref_p"))
        other = max(abs(row[k]-witness[k]) for k in ("p","norm"))
        for k,tol in (("energy_error",1.e-5),("momentum_error",1.e-8)):
            if max(row[k],data[-2][k])>=tol:
                flags.append(k)
        if change>=1.e-4:
            flags.append("step")
        if other>=1.e-4 or witness["balance"]>=1.e-8:
            flags.append("independent")
        if row["status"]!=data[-2]["status"] or row["status"]=="late":
            flags.append("exit")
        comparisons.append(dict(size=size,change=change,independent=other,flags=flags))
        if not flags:
            break
    expected = 1-cos(pi*n/9-pi/45)
    return dict(n=n,delta=delta,wait=wait,baseline=expected,shift=row["norm"]-expected,
                data=data,comparisons=comparisons,witness=witness,flags=comparisons[-1]["flags"])


def review(rows):
    by_clock = {}
    for d in (-1,1,10):
        for w in (0,128,1024):
            group = [rows[f"{d}-{w}-{n}"] for n in (0,1,9,10,17)]
            by_clock[f"{d}-{w}"] = dict(norms=[r["data"][-1]["norm"] for r in group],
                        outcomes=[r["data"][-1]["status"] for r in group],
                        missed_nominal=[r["n"] for r in group if abs(r["shift"])>.01])
    cohort = [rows[k] for k in PARTS]
    return dict(by_clock=by_clock,first_failures={k:rows[k]["comparisons"][0]["flags"]
                for k in PARTS if rows[k]["comparisons"][0]["flags"]},
                reflected=[k for k in PARTS if rows[k]["data"][-1]["status"]=="reflected"],
                late=[k for k in PARTS if rows[k]["data"][-1]["status"]=="late"],
                max_size=max(z["data"][-1]["size"] for z in cohort),
                worst={key:max(r["data"][-1][key] for r in cohort)
                       for key in ("energy_error","momentum_error")},
                check=max(r["comparisons"][-1]["independent"] for r in cohort),flags=[])


if __name__=="__main__":
    run("observer-drift",(*PARTS,"tests"),FILES,evaluate,review)
