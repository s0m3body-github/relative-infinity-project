"""Two recurrences meet. Use the same rule during the encounter as during coasting."""
import sys
import numpy as np
from pathlib import Path
from rip_queue.data import sha
from rip_queue.science import evidence,verdict
from . import motion as m

PAIRS = dict(small=(.60,.60),large=(.85,.85),mixed=(.60,.85))
CASES = ["alone/60","alone/85"]+[f"{p}/{i}" for p in PAIRS for i in range(4)]
GRID = dict(law=m.D,speed=["0.4","0.55"],case=CASES,resolution=["20","40","80"])


def archive():
    return dict(motion=sha(Path(m.__file__)),collision=sha(Path(__file__)))


def read(x,z,a,s,d,direction):
    # The port labels are receiver sides. They never identify an individual pulse.
    half = direction*x>0
    rho = np.sum(abs(z)**2,axis=0)
    w = rho*rho*half
    centre = float((w@x)/sum(w))
    expected = m.profile(x-centre,a,s,d)
    inner = np.vdot(expected[:,half],z[:,half])
    return dict(peak=centre,shape=m.overlap(expected[:,half],z[:,half]),
                phase=float(np.angle(inner)),fraction=float(sum(rho[half])/sum(rho)),
                local=float(sum(rho[abs(x-centre)<8])/sum(rho)))


def run(law,speed,case,resolution,duration=116,distance=20):
    n,d,s = int(resolution),m.fraction(law),float(speed)
    tag,k = case.split("/")
    single = tag=="alone"
    a,b = PAIRS[tag] if not single else (float(k)/100,)*2
    x = m.grid(n,duration+distance+34)
    z = m.profile(x+distance,a,s,d)
    if not single:
        z += 1j**int(k)*m.profile(x-distance,b,-s,d)
    start = m.observe(x,z,d)
    step = m.stepper(n,d)
    peak = 0.
    records = []
    for i in range(1,n*duration+1):
        z = step(z)
        if i%n==0:
            rho = np.sum(abs(z)**2,axis=0)
            peak = max(peak,float(np.max(rho)))
            if i>=n*(duration-6):
                records.append([float(np.sum(x*(rho*(j*x>0))**2)/np.sum((rho*(j*x>0))**2))
                                for j in ((1,) if single else (1,-1))])
    end = m.observe(x,z,d)
    right = read(x,z,a,s,d,1)
    left = read(x,z,b,-s,d,-1) if not single else None
    return dict(parameters=dict(law=law,speed=speed,case=case,resolution=resolution),inputs=archive(),
        distance=distance,duration=duration,start=start,end=end,peak=peak,
        energy=end["E"]-start["E"],charge=abs(end["Q"]-start["Q"]),momentum=end["P"]-start["P"],
        right=right,left=left,trapped=float(np.sum(abs(z[:,abs(x)<7])**2)/(n*end["Q"])),
        final_slopes=np.polyfit(np.arange(7),np.asarray(records),1)[0].tolist())


if __name__=="__main__":
    evidence("reading",run(*sys.argv[1:]))
    verdict("diagnostic")
