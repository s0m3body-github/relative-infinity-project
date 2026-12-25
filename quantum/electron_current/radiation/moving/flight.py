"""Integrate the laboratory energy constraint before testing a moving atom's lifetime."""
import csv
from collections import defaultdict
from fractions import Fraction
from functools import lru_cache
from math import exp, log, pi, sqrt
from pathlib import Path

import numpy as np
from scipy.special import roots_legendre

from simulator.world import Frame
from synthesis.relativity.parity import clocks
from synthesis.consolidation.world.relational.reflector.batch import run, tests
from .. import hydrogen, plaquette
from ..beam_test import records as beam

HERE = Path(__file__).parent
ROOT = HERE.parent
ALPHA = float(hydrogen.atom.ALPHA)
BOHR = 1/ALPHA
SPACINGS = (0., 1., BOHR/2, BOHR)
AXES = ((1,0,0), (1,1,0), (1,1,1), (2,-3,5))
SPEEDS = (0., .338, .6, *(float(beam.VELOCITY[t]/beam.C_CM_NS) for t in ("T19","T22","T23")))
CHANNELS = ("moving","electric","projected")
FILES = [HERE/f for f in ("flight-protocol.md","flight-push.json","test_flight.py")] + [
    Path(f.__file__) for f in (hydrogen, hydrogen.atom, hydrogen.records, plaquette, beam, clocks)
] + [ROOT/f for f in ("beam_test/scans.csv","data/quench.csv","data/kelley_t18.csv")] + [
    Path(hydrogen.atom.__file__).with_name("lifetimes.csv"),Path("simulator/world.py")]
PARTS = ["tests","controls","clocks","beam","widths"] + [
    f"shell-{z}-{a}-{i}-{s}" for z in (1,2) for a in range(4)
    for i in range(len(SPEEDS)) for s in range(1 if i==0 else 2)]


@lru_cache(None)
def atom(z):
    nucleus = float(hydrogen.NUCLEAR_MASS_RATIOS[z])
    gap = .375*(z*ALPHA)**2*nucleus/(1+nucleus)
    return gap/(1+nucleus+gap), gap, float(hydrogen.point_dipole_lifetime(z))


@lru_cache(None)
def sphere(n, original):
    mu, wt = roots_legendre(n)
    # Offset azimuth and permute the polar axis on the direct k grid.
    phi = (np.arange(2*n)+(.371 if original else 0.))*pi/n
    r = np.sqrt(1-mu**2)[:,None]
    unit = np.stack((r*np.cos(phi), r*np.sin(phi), np.broadcast_to(mu[:,None],(n,2*n))),axis=-1)
    if original:
        unit = np.roll(unit,1,axis=2)
    return unit.reshape(-1,3), np.repeat(wt/(4*n),2*n)


def dot(a,b):
    return np.sum(a*b,axis=1)


def integrate(z,speed,axis,h,order,coord):
    """Rates per laboratory time, in units of unrecoiled stationary width."""
    if abs(speed)>.6 or not 0<=h<=BOHR or coord not in ("K","k"):
        raise ValueError("outside the single-shell analysis")
    x,gap,_ = atom(z)
    gamma = 1/sqrt(1-speed**2)
    b = np.array(AXES[axis])*speed/np.linalg.norm(AXES[axis])
    t = (.5*h*gap)**2
    radius = sqrt(t)
    c = (1-x/2)/gamma
    n,weights = sphere(order,coord=="k")
    d = 1-dot(n,b)
    y0 = c/d
    # r = k/Delta. Solve F from the squared mass shell, avoiding differences
    # of two energies nearly 10^8 times larger than the transition.
    defect = 0.
    if coord=="K":
        y = y0.copy()
        for iteration in range(5):
            arg = radius*y[:,None]*n
            packed = np.sqrt(1-arg**2)
            r = np.arcsin(arg)/radius if radius else y[:,None]*n
            dr = n/packed
            f = y-dot(r,b)+x/(2*gamma)*(dot(r,r)-y*y)-c
            df = 1-dot(dr,b)+x/gamma*(dot(r,dr)-y)
            if iteration<4:
                y -= f/df
        jac = 1/packed.prod(axis=1)
        measure = jac*y**3/df
        direction = n
        link = packed**2
    else:
        # A separate radial integral in original momentum. Directly rationalize
        # E_parent - E_ground, then use the unsquared energy delta function.
        u = y0.copy()
        bn = dot(n,b)
        for iteration in range(5):
            r = u[:,None]*n
            arg = radius*r
            kappa = np.sin(arg)/radius if radius else r
            y = np.sqrt(dot(kappa,kappa))
            direction = kappa/y[:,None]
            packed = np.cos(arg)
            dy = dot(direction,n*packed)
            ground = np.sqrt((1-x)**2 + dot(gamma*b-x*r,gamma*b-x*r))
            available = (2-x+2*gamma*u*bn-x*u*u)/(gamma+ground)
            f = y-available
            df = dy+(x*u-gamma*bn)/ground
            if iteration<4:
                u -= f/df
        measure = u*u*y*gamma/(ground*df)
        link = packed**2
    vertex = .5*dot(1-direction**2,link)
    moving = (1-x)*weights*measure*vertex*(1-dot(direction,b))**2
    electric = (1-x)*weights*measure*vertex/gamma**2
    # Old projected momentum convention: kappa is subtracted from the atom.
    a = (n*n)**2
    fourth = a.sum(axis=1)
    third = dot(n**3,b)
    unperturbed = (1-x)*weights*y0**3*d
    t0 = t*y0**2
    projected = unperturbed*(1-.5*t0*(1-fourth))/np.sqrt(
        (1-t0[:,None]*n*n).prod(axis=1))
    first = y0*y0*(.5*fourth+(6*third-7*x*y0*fourth/gamma)/(6*d))
    if np.min(df)<=0 or np.min(y)<=0 or np.max(abs(arg))>=1 or gamma-x*y.max()<=0:
        raise ArithmeticError("invalid physical branch")
    # Independently re-evaluate the conserved gap and the recoil on the two grids.
    em = (2-x+2*gamma*dot(r,b)-x*dot(r,r))/(gamma+np.sqrt(
        (1-x)**2+dot(gamma*b-x*r,gamma*b-x*r)))
    defect = float(max(np.max(abs(f)),np.max(abs(y-em))))
    mean = np.sum(moving[:,None]*r,axis=0)/moving.sum()
    mismatch = np.sqrt(dot(r-y[:,None]*direction,r-y[:,None]*direction))
    return dict(moving=float(moving.sum()),electric=float(electric.sum()),
                projected=float(projected.sum()),defect=defect,
                min_derivative=float(df.min()),mean_k=mean.tolist(),max_k_minus_K=float(mismatch.max()),
                slope=float(np.sum(unperturbed*first)),t=float(t))


def shell(z,a,i,s):
    speed = SPEEDS[i]*(-1 if s else 1)
    gamma = 1/sqrt(1-speed**2)
    x,_,_ = atom(z)
    norm = (1-x)*(1-x/2)**3
    expected = dict(moving=norm/gamma,electric=norm*gamma*(1+speed**2/3),projected=norm/gamma)
    levels = []
    for order in (12,24,48,80):
        sample = {name:[integrate(z,speed,a,h,order,name) for h in SPACINGS] for name in ("K","k")}
        obs = sample["K"]
        pair = max(abs(u[k]/v[k]-1) for u,v in zip(obs,sample["k"]) for k in CHANNELS)
        zero = max(abs(q[0][k]/expected[k]-1) for q in sample.values() for k in CHANNELS)
        defect = max(v["defect"] for q in sample.values() for v in q)
        last = obs[-1]
        slope_error = abs((last["moving"]-obs[0]["moving"])/last["t"]-obs[0]["slope"])/expected["moving"]
        rejected = [k for k,val,limit in (("continuum",zero,1.e-10),("cross",pair,2.e-10),
                    ("shell",defect,1.e-11),("expansion",slope_error,.001)) if val>=limit]
        levels.append(dict(order=order,zero=zero,cross=pair,defect=defect,expansion=slope_error,
                           rates=[r["moving"] for r in obs],rejected=rejected))
    return dict(z=z,axis=a,speed=speed,expected=expected,levels=levels,
                grids=sample,flags=levels[-1]["rejected"])


def counts():
    by = defaultdict(list)
    with (ROOT/"beam_test/scans.csv").open() as source:
        for row in csv.DictReader(source):
            by[row["run"],row["set"]].append((Fraction(row["z_inches"]),int(row["total"]),int(row["background"])))
    tau = atom(1)[2]
    predictions = {}
    out = {}
    for (name,k),pts in by.items():
        obs,lo,hi = map(float,beam.endpoint_ratio(pts))
        length = float((max(pts)[0]-min(pts)[0])*beam.CM_PER_INCH)
        record = dict(observed=obs,low=lo,high=hi,delta_cm=length)
        for kind in ("beat","setting"):
            if (name,kind) not in predictions:
                speed = (float(beam.VELOCITY[name]) if kind=="beat" else
                         float(beam.lab_speed(beam.proper_speed(beam.SETTING_KEV[name])).low))
                predictions[name,kind] = speed,integrate(1,speed/float(beam.C_CM_NS),0,1.,48,"K")
            speed,rates = predictions[name,kind]
            values = dict(speed=speed)
            gamma = 1/sqrt(1-(speed/float(beam.C_CM_NS))**2)
            for key,rate in [(k,rates[k]) for k in CHANNELS]+[("reference",
                    tau/float(hydrogen.point_dipole_lifetime(1,"length"))/gamma)]:
                estimate = -length*rate/(speed*tau)
                values[key] = {"log":estimate,"probability":exp(estimate),"signed":estimate-log(obs),
                               "pass":log(lo)<=estimate<=log(hi)}
            record[kind] = values
        out[name+"/"+k] = record
    return out


def widths():
    rows = []
    for z in (1,2):
        tau = atom(z)[2]/integrate(z,0.,0,1.,48,"K")["moving"]
        ref = float(hydrogen.point_dipole_lifetime(z,"length"))
        for row in hydrogen.width_records(helium=(z==2)):
            y,err = float(row["observed_ns"]),float(row["quoted_ns"])
            rows.append(dict(z=z,name=row["campaign"],tau=tau,reference=ref,observed=y,error=err,
                             signed=(tau-y)/err,standard=(ref-y)/err))
    return rows


def frame_test():
    # A local-clock check. Use a fixed, known exterior with static remote receiver.
    checks = []
    for u in (0., 1.e-4, .1):
        for speed in (0.,.338,.6):
            gamma = 1/sqrt(1-speed**2)
            x,_,_ = atom(1)
            rate = integrate(1,speed,0,0.,64,"k")["moving"]
            lapse = Frame(u).energy(1,0)
            ratio = lapse*rate/((1-x)*(1-x/2)**3)
            pair = [lapse*(1-x/2)/(gamma*(1-sign*speed)) for sign in (-1,1)]
            checks.append(dict(u=u,beta=speed,rate=ratio,clock=Frame(u).clock(speed),
                          frequency=pair,geometric=sqrt(pair[0]*pair[1])/(1-x/2),lapse=lapse))
    known = clocks.run("proper",0,0)
    return dict(checks=checks,lithium=known["lithium"],lift=known["lift"],muon=known["muon"],
                flags=[j for j,z in enumerate(checks) if abs(z["clock"]-z["rate"])>1.e-11
                       or abs(z["geometric"]-z["lapse"])>1.e-11])


def evaluate(part):
    if part=="tests":
        return tests(__package__+".test_flight")
    if part=="controls":
        return tests("simulator.test_plaquette_emission","simulator.test_quench_readout",
                     "synthesis.relativity.parity.test_clocks")
    if part=="clocks":
        return frame_test()
    if part=="beam":
        records = counts()
        failures = {k:[key for key,v in records.items() if not v[k]["moving"]["pass"]]
                    for k in ("beat","setting")}
        return dict(records=records,miss=failures,flags=[] if len(records)==15 and
                    failures=={"beat":["T22/6B"],"setting":[]} else ["counts"])
    if part=="widths":
        rows = widths()
        return dict(rows=rows,flags=[v["name"] for v in rows if abs(v["signed"])>2])
    return shell(*map(int,part.split("-")[1:]))


def review(rows):
    a = {k:v for k,v in rows.items() if k.startswith("shell-")}
    comparisons = []
    reversal = []
    for z in (1,2):
        for i,b in enumerate(SPEEDS):
            group = [a[f"shell-{z}-{j}-{i}-0"] for j in range(len(AXES))]
            for index,h in enumerate(SPACINGS):
                vals = [v["grids"]["K"][index] for v in group]
                noise = max(max(abs(v["levels"][-2]["rates"][index]-q["moving"]),
                                abs(v["grids"]["k"][index]["moving"]-q["moving"])) for v,q in zip(group,vals))
                spread = float(np.ptp([r["moving"] for r in vals]))
                comparisons.append(dict(z=z,speed=b,spacing=h,spread=spread,error=noise,
                    resolved=spread>max(1.e-13,8*noise),ratio=[r["moving"]/group[0]["expected"]["moving"] for r in vals]))
                if i:
                    for j,q in enumerate(vals):
                        alt = a[f"shell-{z}-{j}-{i}-1"]["grids"]["K"][index]
                        reversal.append(max(abs(alt["moving"]-q["moving"]),
                                        float(np.max(abs(np.array(alt["mean_k"])+q["mean_k"])))))
    stats = [{k:max(v["levels"][j][k] for v in a.values()) for k in
              ("order","zero","cross","defect","expansion")}|dict(rejected=sum(bool(v["levels"][j]["rejected"])
              for v in a.values())) for j in range(4)]
    return dict(count=len(a),levels=stats,orientation=comparisons,reverse=max(reversal),
                flags=[] if max(reversal)<1.e-10 else ["reversal"])


if __name__=="__main__":
    run("emitter-flight",PARTS,FILES,evaluate,review)
