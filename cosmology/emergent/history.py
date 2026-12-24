"""Long internal radar records and release of spatially separated patterns."""
import json
import sys
import unittest
import numpy as np
from rip_queue.data import sha
from rip_queue.science import evidence,verdict
from synthesis.consolidation.shear.summarize import collect
from . import radar as r
from . import carrier as c

NAME = "recurring-cosmos-history-run"
RECIPE = r.ROOT/"rip_queue/recipes"/(NAME+".json")
GRID = dict(part=json.loads(RECIPE.read_bytes())["parameters"]["part"]["choices"])
SOURCES = {**r.SOURCES, "history_grid":sha(RECIPE),
           **{k:sha(r.HERE/k) for k in ("radar_results.json","history.md","history.py","test_history.py")}}
OLD = json.loads((r.HERE/"radar_results.json").read_bytes())


def previous(key):
    case,n = key.rsplit("_",1)
    old = OLD["groups"][case][n]
    return old["summary"] if n=="96" else old


def windows(t,phase):
    ticks = phase/(2*np.pi)
    if np.min(np.diff(ticks,axis=1))<=0:
        raise ValueError("lost positive rate")
    last = int(np.interp(t[-1]-2*c.LENGTH,t,ticks[0]))
    if last<8:
        raise ValueError("not enough echoes")
    n = np.arange(last+1)
    send = np.interp(n,ticks[0],t)
    dist = .5*(np.interp(send+2*c.LENGTH,t,ticks[0])-n)
    delta = dist[2:]/dist[:-2]-1
    curve = (dist[4:]-2*dist[2:-2]+dist[:-4])/(4*dist[2:-2])
    freq = np.gradient(ticks[0],t,edge_order=2)
    if np.min(freq)<=0:
        raise ValueError("lost line")
    line = np.interp(send+c.LENGTH,t,freq)/np.interp(send,t,freq)-1
    spacing = np.diff(np.interp(send+c.LENGTH,t,ticks[0]))-1
    ref = np.diff(np.interp(send,t,ticks[1]))
    rel = ref/ref[0]-1.
    down = np.flatnonzero(delta < -1.e-7)
    return dict(min=float(dist.min()),max=float(dist.max()),radar=dist.tolist(),
        rising=int(np.sum(delta>1.e-7)),falling=len(down),
        first_fall=int(down[0]) if len(down) else None,
        bending_up=int(np.sum(curve>1.e-7)),bending_down=int(np.sum(curve< -1.e-7)),
        net=float(dist[-1]/dist[0]-1),drift=float(rel[np.argmax(abs(rel))]),
        line=[float(line.min()),float(line.max())],spacing=[float(spacing.min()),float(spacing.max())])


def diagnostics(s,q,e):
    a,b,p = c.energy(s)
    return dict(charge=float(np.max(abs(c.charge(s)-q))),energy=a+b-e,stress=p,
                mass=float(1.+s.phi.min()),maximum=float(1.+s.phi.max()))


def extrema(rows):
    return dict(charge=max(x["charge"] for x in rows),energy=max((x["energy"] for x in rows),key=abs),
                stress=[min(x["stress"] for x in rows),max(x["stress"] for x in rows)],
                mass=[min(x["mass"] for x in rows),max(x["maximum"] for x in rows)])


def history(key):
    pair,mode,eta,load,res = key.split("_")
    s = c.initial(int(res),pair,mode,float(eta),r.LOAD[load])
    q,e = c.charge(s),sum(c.energy(s)[:2])
    samples,track = [],[]
    t = np.arange(4*1152+1)*.25
    signal = np.empty((2,len(t)),dtype=complex)
    m0 = len(s.x)//2
    for i,at in enumerate(t):
        if i:
            c.advance(s,s.n//4)
        signal[:,i] = s.z[:,:,m0].sum(axis=1)
        if i%48==0:
            samples.append(diagnostics(s,q,e))
            try:
                bodies = r.snapshot(s)["bodies"]
                track.append([float(at),min(b["overlap"] for b in bodies),max(b["tail"] for b in bodies)])
            except ValueError:
                track.append([float(at),0.,1.])
    phase = -np.unwrap(np.angle(signal),axis=1)
    phase -= phase[:,0,None].copy()
    end = 4*r.DURATION+1
    again = r.vector(c.receiver(t[:end],phase[:,:end],c.LENGTH))
    replay = max(abs(a-b) for a,b in zip(again,previous(key)["values"]))
    row = dict(replay=replay,overlap=min(track,key=lambda x:x[1]),
               tail=max(track,key=lambda x:x[2]),**extrema(samples))
    try:
        if np.min(abs(signal))<1.e-6 or np.max(abs(np.diff(phase,axis=1)))>np.pi/2:
            raise ValueError("lost centre or phase")
        row["events"] = windows(t,phase)
    except ValueError as exc:
        row["lost"] = str(exc)
    return row


def locate(wave,unit):
    rho = np.sum(abs(wave)**2,axis=0)
    z = np.sum(rho*unit)/np.sum(rho)
    return float(c.LENGTH*np.angle(z)/(2*np.pi)),float(abs(z))


def release(key):
    dist,mode,eta,load,res = key.split("_")
    n,d = int(res),int(dist)
    s = c.initial(n,"base",mode,float(eta),r.LOAD[load])
    for i,sign in enumerate((-1,1)):
        s.z[i] = np.roll(s.z[i],sign*n*d//2,axis=1)
    q,e = c.charge(s),sum(c.energy(s)[:2])
    unit = np.exp(2j*np.pi*s.x/c.LENGTH)
    samples,positions = [],[]
    for t in range(385):
        if t:
            c.advance(s,n)
        if t%12==0:
            samples.append(diagnostics(s,q,e))
        positions.append([locate(w,unit) for w in s.z])
    data = np.array(positions)
    track = np.unwrap(data[:,:,0]*2*np.pi/c.LENGTH,axis=0)*c.LENGTH/(2*np.pi)
    gap = track[:,1]-track[:,0]
    shortest = abs((gap+c.LENGTH/2)%c.LENGTH-c.LENGTH/2)
    crossings = np.flatnonzero(gap[1:]*gap[:-1]<=0)
    return dict(min_resultant=float(np.min(data[:,:,1])),min_sep=float(shortest.min()),
        max_sep=float(shortest.max()),at48=float(gap[48]-d),at96=float(gap[96]-d),
        first_cross=int(crossings[0]+1) if len(crossings) else None,
        signed=gap[::4].tolist(),max_change=float(np.max(abs(gap-d))),
        max_jump=float(np.max(abs(np.diff(track,axis=0)))),**extrema(samples))


def summary():
    if OLD["sources"]!=r.SOURCES:
        raise ValueError("earlier controls changed")
    runs,inputs = collect(NAME,GRID,lambda x:x["sources"]==SOURCES)
    groups,flags,warnings = {},[],[]
    for key in GRID["part"]:
        row = runs[key,]["row"]
        name,n = key.rsplit("_",1)
        groups.setdefault(name,{})[n] = row
        if row["charge"]>1.e-8 or row.get("replay",0.)>1.e-9:
            flags.append(key)
        if name.startswith("time_"):
            if "lost" in row or row["overlap"][1]<.99 or row["tail"][2]>.01:
                warnings.append(key)
        else:
            if ("_fixed_" in name or name.startswith("pair_24_")) and row["max_change"]>1.e-6:
                flags.append(key)
            if row["min_resultant"]<.5 or row["max_jump"]>c.LENGTH/4:
                warnings.append(key)
    approach,reverse,early_all = [],[],[]
    for name,rows in groups.items():
        a,b,d = (rows[str(n)] for n in c.MESH)
        if name.startswith("pair_"):
            if d["at96"] < -4*abs(d["at96"]-b["at96"])-1.e-6 and min(
                    x["min_resultant"] for x in (a,b,d))>=.5:
                approach.append(name)
        elif name[5:] in OLD["early"]:
            if all(min(previous(name[5:]+"_"+str(n))["values"][:4])>0 for n in c.MESH):
                early_all.append(name)
            if all("events" in x and x["events"]["falling"]>0 for x in (a,b,d)):
                reverse.append(name)
    tests = unittest.TextTestRunner(verbosity=2).run(
        unittest.defaultTestLoader.loadTestsFromName(__package__+".test_history"))
    if not tests.wasSuccessful():
        flags.append("tests")
    return dict(sources=SOURCES,inputs=inputs,tests=tests.testsRun,groups=groups,
                approach=approach,early_all=early_all,reverse=reverse,flags=flags,warnings=warnings)


if __name__=="__main__":
    if len(sys.argv)>1:
        key = sys.argv[1]
        family,args = key.split("_",1)
        row = history(args) if family=="time" else release(args)
        evidence("reading",dict(parameters=dict(part=key),sources=SOURCES,row=row))
        verdict("diagnostic")
    else:
        results = summary()
        evidence("summary",results)
        verdict("gap" if results["flags"] else "diagnostic")
