"""Separate coherent overlap from reciprocal scalar exchange and test causality."""
from copy import deepcopy
import sys
import json
import unittest
import numpy as np
from rip_queue.data import sha
from rip_queue.science import evidence,verdict
from synthesis.consolidation.shear.summarize import collect
from . import carrier as c, radar as r

NAME = "recurring-cosmos-mediation-run"
RECIPE = r.ROOT/"rip_queue/recipes"/(NAME+".json")
GRID = dict(part=json.loads(RECIPE.read_bytes())["parameters"]["part"]["choices"])
SOURCES = {k:sha(r.HERE/k) for k in ("carrier.py","mediation.py","test_mediation.py","mediation.md")}
SOURCES.update(motion=sha(r.Path(c.motion.__file__)),recipe=sha(RECIPE))


def empty(n,eta,load):
    x = np.arange(-96*n,96*n)/n
    return c.State(n,load*c.OMEGA**2,eta,x,np.zeros((2,2,len(x)),complex),
                   np.zeros_like(x),np.zeros_like(x))


def pair(d,kind,a,eta,load,n,turn):
    s = empty(n,eta,load)
    u = c.profile(s.x+d/2,.60,1.,1.)
    v = c.profile(s.x-d/2,a,1.,1.)*np.exp(1j*turn*np.pi/4)
    s.contact = float(np.sum(abs(u)*abs(v))/np.sqrt(np.sum(abs(u)**2)*np.sum(abs(v)**2)))
    s.z[0] = u
    s.z[int(kind=="separate")] += v
    return s


def read(s):
    rho = np.sum(abs(s.z)**2,axis=(0,1))
    mid = len(s.x)//2
    indices = [int(np.argmax(rho[:mid])),mid+int(np.argmax(rho[mid:]))]
    if min(indices[0],mid-indices[0],indices[1]-mid,len(s.x)-1-indices[1])<2:
        return None
    def peak(i):
        left,y,right = rho[i-1:i+2]
        return float(s.x[i]+.5*(left-right)/(left-2*y+right)/s.n)
    lo,hi = map(peak,indices)
    return hi-lo,lo,hi


def release(key):
    kind,size,shape,eta,load,turn,res = key.split("_")
    d,n = int(size),int(res)
    s = pair(d,kind,.6 if shape=="equal" else .85,float(eta),float(load),n,int(turn))
    initial = c.charge(s)
    start = read(s)
    times = (48,96,2*d+36)
    readings = {}
    loss = None
    for at in range(1,max(times)+1):
        c.advance(s,n)
        value = read(s)
        if value is None or value[0]<4:
            loss = at
            break
        if at in times:
            readings[str(at)] = [x-y for x,y in zip(value,start)]
    return dict(contact=s.contact,initial=initial.tolist(),start=start,lost=loss,readings=readings,
                charge_error=float(np.max(abs(c.charge(s)-initial))))


def delay(d,eta,n,kind):
    s = empty(n,eta,.5)
    s.z[0] = c.profile(s.x,.6,1.,1.)
    c.advance(s,12*n)
    b = deepcopy(s)
    x = b.x-d
    window = np.maximum(0.,1.-(x/4)**2)**4
    if kind=="matter":
        b.z[1] = c.profile(x,.85,1.,1.)*window
    else:
        b.phi += .01*window
    front = 12+d-4
    first = coarse = violation = None
    peak = early = 0.
    mid = len(x)//2
    for j in range((2*d+24)*4+1):
        if j:
            for system in (s,b):
                c.advance(system,n//4)
        t = 12+j/4
        gap = float(max(abs(b.phi[mid]-s.phi[mid]),abs(b.pi[mid]-s.pi[mid]),
                        np.max(abs(b.z[0,:,mid]-s.z[0,:,mid]))))
        peak = max(peak,gap)
        if t<front:
            early = max(early,gap)
            if violation is None and gap>1.e-13:
                violation = t
        if first is None and gap>1.e-10:
            first = t
        if coarse is None and gap>1.e-7:
            coarse = t
    return dict(front=front,first=first,coarse=coarse,peak=peak,violation=violation,early=early)


def summary():
    jobs,inputs = collect(NAME,GRID,lambda x:x["sources"]==SOURCES)
    data = {k:jobs[k,]["row"] for k in GRID["part"]}
    flags,loss,missed = [],[],[]
    groups = {}
    for key,x in data.items():
        fields = key.split("_")
        if fields[0]=="delay":
            if x["violation"] is not None:
                flags.append(key)
            if x["first"] is None or x["coarse"] is None:
                missed.append(key)
            continue
        if x["charge_error"]>1.e-8:
            flags.append(key)
        if x["lost"] is not None:
            loss.append(key)
        kind,d,shape,eta,load,turn,res = fields
        if load=="0":
            continue
        zero = data["_".join((kind,d,shape,"0","0",turn,res))]
        tag = "_".join((kind,d,shape,eta,res))
        bucket = groups.setdefault(tag,dict(phases={},contact=x["contact"]))
        pick = str(2*int(d)+36)
        if pick in x["readings"] and pick in zero["readings"]:
            a,b = x["readings"][pick][0],zero["readings"][pick][0]
            bucket["phases"][turn] = dict(raw=a,off=b,difference=a-b)
    for group in groups.values():
        vals = list(group["phases"].values())
        if vals:
            group["intervals"] = {k:[min(v[k] for v in vals),max(v[k] for v in vals)]
                                  for k in ("raw","off","difference")}
    tests = unittest.TextTestRunner(verbosity=2).run(
        unittest.defaultTestLoader.loadTestsFromName(__package__+".test_mediation"))
    if not tests.wasSuccessful():
        flags.append("tests")
    return dict(tests=tests.testsRun,sources=SOURCES,inputs=inputs,flags=flags,lost=loss,
                missed=missed,groups=groups,rows=data)


if __name__=="__main__":
    if len(sys.argv)>1:
        key = sys.argv[1]
        if key.startswith("delay_"):
            _,kind,d,eta,n = key.split("_")
            row = delay(int(d),float(eta),int(n),kind)
        else:
            row = release(key)
        evidence("reading",dict(parameters=dict(part=key),sources=SOURCES,row=row))
        verdict("diagnostic")
    else:
        results = summary()
        evidence("summary",results)
        verdict("gap" if results["flags"] else "diagnostic")
