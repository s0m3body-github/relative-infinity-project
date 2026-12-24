"""Hold the radar path fixed when changing the size and load of the ring."""
import json
import sys
import unittest
import numpy as np
from numba import njit
from rip_queue.data import sha
from rip_queue.science import evidence,verdict
from synthesis.consolidation.shear.summarize import collect
from . import carrier as c, radar as r

NAME = "recurring-cosmos-turn-run"
RECIPE = r.ROOT/"rip_queue/recipes"/(NAME+".json")
GRID = dict(part=json.loads(RECIPE.read_bytes())["parameters"]["part"]["choices"])
SOURCES = {k:sha(r.HERE/k) for k in ("carrier.py","turn.py","test_turn.py","turn.md","history_results.json")}
SOURCES.update(motion=sha(r.Path(c.motion.__file__)),recipe=sha(RECIPE))
BASE = "pair_48_1_0"
PATH = 96


def initial(n,length,kind,v):
    x = np.arange(-length*n//2,length*n//2)/n
    local = (x+24.)%48.-24. if kind=="tile" else x
    z = np.stack([c.profile(local,a,.9,1.) for a in c.ANGLES["base"]])
    if kind=="single":
        z[1] = 0.
    kappa = 0. if kind=="passive" else .5*c.OMEGA**2
    return c.State(n,kappa,0.,x,z,np.full_like(x,-.1),np.full_like(x,v*c.OMEGA))


@njit
def steps(z,f,p,n,kap,count,omega):
    sign = 1 if count>0 else -1
    half = sign*.5/n*(c.OMEGA**2-omega**2)
    for _ in range(abs(count)):
        for j in range(len(f)):
            p[j] += half*f[j]
        c.kernel(z,f,p,n,kap,0.,sign)
        for j in range(len(f)):
            p[j] += half*f[j]


def advance(s,count,w):
    if w==c.OMEGA:
        c.advance(s,count)
    else:
        steps(s.z,s.phi,s.pi,s.n,s.kappa,count,w)


def energy(s,w):
    if not s.kappa:
        return None
    profiles = [c.motion.fields(z,1/s.n,0.) for z in s.z]
    scale = 2*s.kappa*s.n
    gradient = s.n*(np.roll(s.phi,-1)-s.phi)
    return [float(sum(p["E"].sum() for p in profiles)/s.n),
            float(sum((s.phi*p["weight"]).sum() for p in profiles)/s.n),
            float((s.pi**2).sum()/scale),float(((c.SPEED*gradient)**2).sum()/scale),
            float(w*w*(s.phi**2).sum()/scale)]


def echoes(t,cycles):
    if np.min(np.diff(cycles))<=0:
        raise ValueError("lost positive rate")
    last = int(np.interp(t[-1]-PATH,t,cycles))
    n = np.arange(last+1)
    if last<4:
        raise ValueError("not enough echoes")
    sends = np.interp(n,cycles,t)
    dist = .5*(np.interp(sends+PATH,t,cycles)-n)
    delta = dist[2:]/dist[:-2]-1
    down = np.flatnonzero(delta< -1.e-7)
    first = int(down[0]) if len(down) else None
    peak = int(np.argmax(dist))
    rate = np.gradient(cycles,t,edge_order=2)
    if np.min(rate)<=0:
        raise ValueError("lost carrier")
    x = t[t<=t[-1]-PATH]
    diff = np.interp(x+PATH,t,rate)-rate[:len(x)]
    crosses = np.flatnonzero((diff[1:]<=0.) & (diff[:-1]>0.))
    turning = None
    if len(crosses):
        i = crosses[0]
        turning = float(x[i]+(x[i+1]-x[i])*diff[i]/(diff[i]-diff[i+1])+PATH/2)
    return dict(first_fall=first,peak=peak,peak_middle=float(sends[peak]+PATH/2),
        first_middle=None if first is None else float(sends[first]+PATH/2),
        derivative_cross=turning,radar=dist.tolist(),send=sends.tolist())


def frozen(t,phi):
    omega = (1.+phi)*np.cos(.60)/(2*np.pi)
    count = np.r_[0.,np.cumsum(.125*(omega[1:]+omega[:-1]))]
    out = echoes(t,count)
    out.pop("send")
    return out


def maximum(t,x):
    i = int(np.argmax(x))
    return dict(t=float(t[i]),value=float(x[i]),edge=(i==0 or i==len(x)-1))


def trial(key):
    kind,L,k,v,n = key.split("_")
    s = initial(int(n),int(L),kind,float(v))
    w = float(k)*c.OMEGA
    q = c.charge(s)
    t = np.arange(384*4+1)*.25
    signal = np.empty(len(t),dtype=complex)
    phi,mean = np.empty_like(t),np.empty_like(t)
    record,totals,work = [],[],[]
    pos = len(s.x)//2
    err,low = 0.,1.
    for i,at in enumerate(t):
        if i:
            advance(s,s.n//4,w)
        signal[i] = s.z[0,:,pos].sum()
        phi[i],mean[i] = s.phi[pos],s.phi.mean()
        low = min(low,1.+float(s.phi.min()))
        if i%16==0:
            parts = energy(s,w)
            if parts is not None:
                totals.append(sum(parts))
                work.append(sum(parts[:2]))
            err = max(err,float(np.max(abs(c.charge(s)-q))))
            record.append([float(at),float(phi[i]),float(mean[i]),float(s.pi[pos]),float(s.pi.mean()),parts])
    phase = -np.unwrap(np.angle(signal))
    cycles = (phase-phase[0])/(2*np.pi)
    for line,tick in zip(record,cycles[::16]):
        line.append(float(tick))
    row = dict(track=record,maximum=maximum(t,phi),mean_maximum=maximum(t,mean),
               charge=err,minimum_mass=low,energy=None,matter_gain=None)
    if totals:
        row.update(energy=max((x-totals[0] for x in totals),key=abs),
                   matter_gain=[min(work)-work[0],max(work)-work[0]])
    try:
        if np.min(abs(signal))<1.e-6 or np.max(abs(np.diff(phase)))>np.pi/2:
            raise ValueError("lost centre or phase")
        row["observed"] = echoes(t,cycles)
        row["local"] = frozen(t,phi)
        row["mean"] = frozen(t,mean)
    except ValueError as exc:
        row["lost"] = str(exc)
    return row


def summary():
    jobs,inputs = collect(NAME,GRID,lambda x:x["sources"]==SOURCES)
    data = {k:jobs[k,]["row"] for k in GRID["part"]}
    previous = json.loads((r.HERE/"history_results.json").read_bytes())["groups"]["time_base_low_0_mid"]
    flags,replays,overview = [],{},{}
    for key,row in data.items():
        name,n = key.rsplit("_",1)
        if "lost" in row or row["charge"]>1.e-8 or row["minimum_mass"]<=0.:
            flags.append(key)
        if "lost" in row:
            continue
        obs = row["observed"]
        if name==BASE or name.startswith("tile_"):
            radar = previous[n]["events"]["radar"]
            replays[key] = max(abs(a-b) for a,b in zip(obs["radar"],radar))
            if replays[key]>1.e-9 or len(obs["radar"])>len(radar):
                flags.append(key+" replay")
        def compare(record):
            alt = row[record]
            return [alt["first_fall"],alt["peak_middle"],
                    max(abs(a-b) for a,b in zip(alt["radar"],obs["radar"]))]
        overview.setdefault(name,{})[n] = dict(fall=obs["first_fall"],peak=obs["peak_middle"],
            stationary=obs["derivative_cross"],centre=row["maximum"]["t"],mean=row["mean_maximum"]["t"],
            local=compare("local"),average=compare("mean"),gain=row["matter_gain"],error=row["energy"])
    tests = unittest.TextTestRunner(verbosity=2).run(
        unittest.defaultTestLoader.loadTestsFromName(__package__+".test_turn"))
    if not tests.wasSuccessful():
        flags.append("tests")
    return dict(tests=tests.testsRun,flags=flags,sources=SOURCES,inputs=inputs,rows=data,
                replays=replays,overview=overview,
                columns=["time","centre","mean","velocity","mean_velocity",
                         ["bare","interaction","kinetic","gradient","potential"],"cycles"])


if __name__=="__main__":
    if len(sys.argv)>1:
        key = sys.argv[1]
        evidence("reading",dict(parameters=dict(part=key),sources=SOURCES,row=trial(key)))
        verdict("diagnostic")
    else:
        results = summary()
        evidence("summary",results)
        verdict("gap" if results["flags"] else "diagnostic")
