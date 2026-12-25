"""Independent high-speed and packet-transport tests of a transverse field band."""
from math import pi, sqrt
from pathlib import Path
import numpy as np
from scipy.optimize import brentq

from . import ring
from synthesis.consolidation.world.relational.observer import common_power as power
from synthesis.consolidation.world.relational.reflector.batch import run, tests

HERE = Path(__file__).parent
WORLD = HERE.parents[3]/"synthesis/consolidation/world"
FILES = ring.FILES+power.FILES+[power.__file__]+[HERE/n for n in (
    "ring.py","emitter-ring.json","limit-protocol.md","limit-push.json","test_limit.py")
]+[WORLD/n for n in ("test_status.py","reaction/test_matched_grid.py")]
LAWS = ((0.,0.),(1/6,0.),(1/3,0.),(1/6,pi/2-7/6))
SPEEDS = (.60,sqrt(1-ring.IONS[0]["gamma"][0]**-2),.80,.90,.99,.999)
PARTS = ["ideal","stage-survival","control","tests","regression"]+[
    f"band-{i}" for i in range(4)]+[
    f"ion-{i}-{j}-{k}" for i in range(4) for j in range(len(SPEEDS)) for k in (0,1)]


def wave(q,j):
    """Frequency in h^-1 units and gradient at q=hk. Excludes k=0."""
    c,d = LAWS[j]
    z = np.sin(q/2)
    K = 2*z*(1+z*z*(c+d*z*z))
    C = np.cos(q/2)*(1+z*z*(3*c+5*d*z*z))
    omega = np.linalg.norm(K,axis=-1)
    return omega, K*C/omega[...,None]


def probe(j,index,small):
    b = SPEEDS[index]
    h = (1.,1/65536)[small]
    E = h*380000/sqrt(1-b*b)
    lines = []
    flags = []
    for axis in ((1,0,0),(20,1,0),(1,1,0),(1,1,1),(-1,0,0)):
        n = axis/np.linalg.norm(axis)
        def energies(t):
            om = wave(np.asarray(t)[...,None]*n,j)[0]
            transfer = t*(t-2*b*E*n[0])
            return (om+transfer/(E+np.sqrt(E**2+transfer)),
                    om+(transfer-om**2)/(2*E),E-om)
        grid = np.linspace(.00001,pi/max(abs(n)),4097)
        val = energies(grid)[0]
        roots = []
        for i in np.flatnonzero(np.signbit(val[:-1])!=np.signbit(val[1:])):
            u = brentq(lambda t: energies(t)[0],grid[i],grid[i+1],xtol=1.e-14)
            a,z,out = map(float,energies(u))
            roots.append([u,a,z,out])
            if max(abs(a),abs(z))>=1.e-10 or out<=0:
                flags.append("kinematics")
        if (j==3 or n[0]<0) and roots:
            flags.append("exclusion")
        lines.append(dict(axis=list(axis),roots=roots,edge=float(val[-1])))
    if not small and bool(lines[0]["roots"])!=(b>floor(j)):
        flags.append("face")
    return dict(speed=b,h=h,index=j,lines=lines,flags=flags)


def floor(j):
    return [2/pi,7/(3*pi),8/(3*pi),1.][j]


def band(j):
    c,d = LAWS[j]
    # Maximum of sqrt(1-z)*(1+3cz+5dz^2), z=sin^2(s).
    z = max([0.]+[float(v.real) for v in np.roots([-25*d,20*d-9*c,6*c-1])
                  if abs(v.imag)<1.e-12 and 0<v.real<1])
    maximum = sqrt(1-z)*(1+3*c*z+5*d*z*z)
    qs = np.linspace(.0001,pi,65537)
    samples,flags = [],[]
    error = 0.
    for axis in ring.f.AXES:
        n = axis/np.linalg.norm(axis)
        k = qs[:,None]*(n/max(abs(n)))
        w,v = wave(k,j)
        low = float(np.min(w/np.linalg.norm(k,axis=1)))
        high = float(np.max(np.linalg.norm(v,axis=1)))
        if low<floor(j)-1.e-12 or high>maximum+1.e-12:
            flags.append("band")
        if axis==(1,0,0) and max(abs(low-floor(j)),abs(high-maximum))>1.e-8:
            flags.append("peak")
        slip = []
        for size in (.8,.4,.2,.1,.05):
            q = n*size
            vg = wave(q,j)[1]
            step = 1.e-6*np.eye(3)
            fd = (wave(q+step,j)[0]-wave(q-step,j)[0])/2.e-6
            error = max(error,float(np.linalg.norm(fd-vg)))
            slip.append(float(np.linalg.norm(np.cross(n,vg))))
        if axis==(2,-3,5):
            if abs(slip[-2]/slip[-1]/[4,16,4,16][j]-1)>.05:
                flags.append("ratio")
        elif max(slip)>1.e-14:
            flags.append("symmetry")
        samples.append(dict(axis=list(axis),low=low,high=high,slip=slip))
    if error>=1.e-7 or (maximum>1)!=(j>1):
        flags.append("velocity")
    return dict(c=c,d=d,peak=maximum,q_peak=float(2*np.arcsin(sqrt(z))),floor=floor(j),
                samples=samples,velocity_error=error,flags=flags)


def evaluate(part):
    if part=="tests":
        return tests(__package__+".test_limit")
    if part=="regression":
        return tests("synthesis.consolidation.world.test_status",
                     "synthesis.consolidation.world.reaction.test_matched_grid",
                     power.__package__+".test_common_power","simulator.test_hoi")
    if part in ("ideal","stage-survival","control"):
        return power.evaluate(part)
    kind,*args = part.split("-")
    return (probe if kind=="ion" else band)(*map(int,args))


def review(rows):
    bands = [rows[f"band-{j}"] for j in range(4)]
    results = [v for k,v in rows.items() if k.startswith("ion-")]
    counts = [[sum(len(v["lines"][0]["roots"]) for v in results
                   if v["index"]==j and v["h"]==h) for j in range(4)]
              for h in (1.,1/65536)]
    err = max(abs(x) for v in results for line in v["lines"] for root in line["roots"]
              for x in root[1:3])
    return dict(peak=[v["peak"] for v in bands],ratio=[v["samples"][-1]["slip"][-2]/
                v["samples"][-1]["slip"][-1] for v in bands],counts=counts,energy=err,
                gradient=max(v["velocity_error"] for v in bands),flags=[])


if __name__=="__main__":
    run("emitter-limit",PARTS,FILES,evaluate,review)
