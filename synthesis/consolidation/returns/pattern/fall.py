"""Externally prescribed static load. Varying the nonlinear coefficient is a separate control."""
from pathlib import Path
import csv
import sys
import numpy as np
from scipy.optimize import brentq
from rip_queue.data import sha
from rip_queue.science import evidence,verdict
from . import motion as m
from . import motion_score as score

LOADS = dict(up=(.025,0.),down=(-.025,0.),plus=(0.,.0012),minus=(0.,-.0012),
             shallow=(0.,.0003),opposite=(0.,-.0003))
GRID = dict(law=m.D,angle=m.ANGLES,response=["mix","both"],load=list(LOADS),resolution=m.MESH)
ROOT = Path("gravity/material_universality/data")
MASSES = ROOT/"composition.csv"
FALL = ROOT/"earth_fall.csv"
LI = 7.0160034366-.00054858


def archive():
    return dict(motion=sha(Path(m.__file__)),clocks=sha(Path(score.__file__)),
        laser=sha(score.ION),source=sha(Path(__file__)),isotopes=sha(MASSES),fall=sha(FALL))


def mass(a,d):
    return float(4*(np.sin(a)+4*d*(np.sin(a)-a*np.cos(a))))


def calibration(a,d,response):
    inertia = mass(a,d)
    weight = float(4*np.sin(a) if response=="mix" else 4*a*np.cos(a))
    return dict(angle=a,inertia=inertia,weight=weight,ratio=weight/inertia)


def transfer(a,d,response):
    # One unit of inertia in u for all three carriers. Optical frequencies remain
    # independently measured reference inputs. No parameter is fitted to any residual.
    with MASSES.open() as f:
        masses = {r["sample"]:float(r["atomic_mass_u"]) for r in csv.DictReader(f)
                  if r["sample"] in ("Rb85","Rb87")}
    with FALL.open() as f:
        info = next(r for r in csv.DictReader(f) if r["pair"]=="Rb85-Rb87")
    masses["Li"] = LI
    unit = masses["Rb87"]/mass(a,d)
    def angle(value):
        return brentq(lambda z:mass(z,d)*unit-value,0.,1.2,xtol=1.e-15)
    values = {k:calibration(angle(v),d,response) for k,v in masses.items()}
    y,z = (values[key]["ratio"] for key in ("Rb85","Rb87"))
    eta = 2*(y-z)/(y+z)*10.**(-int(info["unit_power"]))
    obs = float(info["eta"])
    sigma = float(np.hypot(float(info["stat"]),float(info["syst"])))
    def check(v):
        return dict(observed=obs,sigma=sigma,prediction=v,z=(v-obs)/sigma,inside=abs(v-obs)<=1.96*sigma)
    return dict(**values,unit=unit,fall=dict(**check(eta),reference=check(0.)),
                clocks=score.ion(values["Li"]["angle"],d))


def run(law,angle,response,load,resolution,duration=44):
    a,d,n = float(angle),m.fraction(law),int(resolution)
    b,slope = LOADS[load]
    x = m.grid(n,duration+50)
    # The unperturbed state at the centre, subject to the same static load there.
    g = 1.+b if response=="both" else 1.
    z = m.profile((1+b)*x,a*g,0.,d)*np.sqrt((1+b)/g)
    mass_term = 1+b+slope*x
    link = mass_term if response=="both" else np.ones_like(x)
    basic = m.stepper(n,d,mass_term)
    def half(z):
        if response=="mix":
            return z
        rho = abs(z)**2
        return z*np.exp(.5j*(link-1)/n*(d*rho+(1-d)*rho[::-1]))
    trace,reading,forces = [],[],[]
    base = m.clock(x,z,0.)
    for k in range(n*duration+1):
        if k%(n//2)==0:
            w = m.observe(x,z,d,mass_term,link)
            trace.append(w)
            reading.append(np.vdot(base,m.clock(x,z,w["centre"])))
            u,v = abs(z)**2
            interaction = np.sum((1-d)*u*v+.5*d*(u*u+v*v))/n
            forces.append(-slope*(w["weight"]-(interaction if response=="both" else 0.)))
        if k<n*duration:
            z = half(basic(half(z)))
    t = np.arange(len(trace))*.5
    def accel(key,start=0):
        if not slope:
            return None
        return float(-2*np.polyfit(t[start:],[w[key] for w in trace[start:]],2)[0]/slope)
    rate = float(np.polyfit(t,-np.unwrap(np.angle(reading)),1)[0])
    impulse = float(.5*(sum(forces)-.5*(forces[0]+forces[-1])))
    initial,end = trace[0],trace[-1]
    return dict(parameters=dict(law=law,angle=angle,response=response,load=load,resolution=resolution),
        inputs=archive(),duration=duration,initial=initial,end=end,impulse=impulse,
        expected=float((1+b)*np.cos(a*g)) if not slope else None,rate=rate,
        prediction=calibration(a,d,response),accel=accel("X"),late=accel("X",duration),
        transported=accel("centre"),force_error=end["P"]-initial["P"]-impulse,
        charge=max(abs(w["Q"]-4*a) for w in trace),
        edge=max(w["edge"] for w in trace),energy=max(abs(w["E"]-initial["E"]) for w in trace))


if __name__=="__main__":
    evidence("reading",run(*sys.argv[1:]))
    verdict("diagnostic")
