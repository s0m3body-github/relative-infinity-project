"""One source is preserved at every real crossing. No in-place overwrite."""
from math import pi,cos,sin,sqrt
import numpy as np
from . import cut, readiness, program as p, courier as c, tandem
from .reliability import trig
from .isolation_margin import U,PI,up
from ..reflector.batch import run, tests

HERE = p.HERE
FILES = readiness.FILES+[HERE/f for f in ("readiness.py","test_renew.py",
    "regeneration-protocol.md","regeneration-push.json","observer-readiness.json")]
DELAYS = (10,25,50,100,140,175)
DEPTH = (8,6,4,2,1,0)
PARTS = ["tests","budget","reuse","disturb"]+[f"delay-{i}" for i in DELAYS]+[
    f"sample-{i}" for i in range(-7,8)]+[f"stop-{t}-{n}" for t,d in zip(DELAYS,DEPTH)
                                        for n in range(d+1)]


def restore(x):
    return sin(pi*x/2)


def certify(t):
    if t:
        if t<=100:
            # pi*f=pi/2+z. Use sin(z) for the normalized difference.
            a,b = PI[0]*t//200,up(PI[1]*t,200)
            l,h = (a+trig(a,True)[0])//2,up(b+trig(b,True)[1],2)
            lo,hi = U-trig(h,True)[1],U-trig(l,True)[0]
        else:
            lo,hi = readiness.loss(t*U//100)
    else:
        lo = hi = U
    rows = []
    first = None
    for i in range(10):
        if hi<14670276*(U//10**12):
            if first is None:
                first = i
        elif lo<=14680280*(U//10**12):
            raise ArithmeticError("cannot decide this depth")
        rows.append((lo,hi))
        a,b = lo*PI[0]//(2*U),up(hi*PI[1],2*U)
        lo,hi = max(0,U-trig(a,False)[1]),min(U,U-trig(b,False)[0])
    return dict(first=first,ticks=U,errors=rows)


def prepare(c0,n,repeat=False,phase=0.):
    x = [0.]
    m = np.ones(n+1)
    m[0] = c.M
    v = [.5]
    z = np.zeros((n+1,4),complex)
    z[0,:2] = sqrt((1+c0)/2),sqrt((1-c0)/2)
    graph = []
    for j in range(1,n+1):
        parent = 0 if repeat else j-1
        t = 6*j-3.
        v.append(1/18 if not parent%2 else .5)
        x.append(x[parent]+(v[parent]-v[-1])*t)
        # Reversed second-mode convention, same Hamiltonian. Logical pi/4.
        z[j,:2] = sqrt(.5),-sqrt(.5)*np.exp(1j*phase)
        graph.append((0,parent,j,0))
    return np.array(x),m*np.array(v),m,z,np.array(graph,dtype=np.int64)


def integrate(state,k):
    x,mom,m,z,links = state
    times = np.arange(6,6*len(x),6)
    if k:
        y,_,peak,_ = tandem.world.integrate(*(a.copy() for a in state),times,k)
    else:
        y = tandem.direct(state,times)
        peak = np.zeros(3)
    start = tandem.budget(np.column_stack((x,mom,z)),m,links)
    cost = np.maximum(peak,np.max(abs(np.array([tandem.budget(a,m,links)-start for a in y])),axis=0))
    out = y[-1]
    return dict(size=k,c=(abs(out[:,2])**2-abs(out[:,3])**2).tolist(),start=start.tolist(),
                defects=cost.tolist(),recoil=float(max(abs((out[:,1].real-mom)/m))),
                source=float(max(abs(out[0,2:]-z[0]))),
                discarded=float((abs(out[:-1,2:])**2).sum()))


def chain(c0,n,repeat=False,phase=0.):
    state = prepare(c0,n,repeat,phase)
    ideal = [c0]
    for j in range(n):
        ideal.append(restore(ideal[0 if repeat else -1]))
    rows = []
    for k in (0,128,512,2048):
        r = integrate(state,k)
        r["difference"] = max(abs(a-b) for a,b in zip(r["c"],rows[0]["c"] if rows else ideal))
        energy,momentum,action = r["defects"]
        precision = r["difference"]<1.e-6 if not phase or k else True
        r["good"] = bool(energy<2.e-5 and max(momentum,action)<1.e-8 and precision
                         and (phase or max(r["source"],r["recoil"])<1.e-7))
        rows.append(r)
        if k>=512 and r["good"]:
            break
    return dict(ideal=ideal,levels=rows,flags=[] if rows[0]["good"] and rows[-1]["good"] else ["chain"])


def given(t):
    return -cos(pi*c.fraction(t/100))


def stop(t,n):
    x = given(t)
    for _ in range(n):
        x = restore(x)
    stored = p.ORIENT[-1].astype(float)
    stored[5] *= x
    table = p.read(stored,p.advance(p.H))
    pop = np.sin(table)**2
    fired = np.flatnonzero(pop[:,2478]>p.THRESHOLD)
    other = float(pop[:-1,2478].max()-p.THRESHOLD)
    response = p.endgame(float(table[-1,2478]))
    correct = n==DEPTH[DELAYS.index(t)]
    bad = np.flatnonzero(p.target(pop)!=p.reference(352))
    ok = (other<0 and int(correct)==len(fired) and
          max(abs(v+int(correct)) for v in response["target"])<1.e-5 and
          (not correct or len(bad)==0))
    return dict(t=t,n=n,error=1-x,wrong=len(bad),other=other,active=fired.tolist(),
                response=response,flags=[] if ok else ["terminal"])


def budget():
    out = []
    for t,n in zip(DELAYS,DEPTH):
        item = certify(t)
        out.append(dict(t=t,depth=n,delay=0 if not n else 6*n-.75,
                        finish=t/100+(0 if not n else 6*n-.75),**item))
    controls = []
    for e in (-.01,-.001,0.,.001,.01):
        x = 1.
        for _ in range(8):
            x = sin(pi*x*(1+e)/2)
        controls.append([e,1-x])
    return dict(data=out,wrong_side=given(-10),tie=certify(0),scale_errors=controls,
                flags=[z["t"] for z in out if z["first"]!=z["depth"]])


def evaluate(part):
    if part=="tests":
        return tests(__package__+".test_renew")
    if part=="budget":
        return budget()
    if part=="reuse":
        return chain(given(100),4,True)
    if part=="disturb":
        return chain(.5,1,False,.005)
    mode,index = part.split("-",1)
    if mode=="stop":
        return stop(*map(int,index.split("-")))
    i = int(index)
    if mode=="delay":
        return chain(given(i),9)
    return chain((1 if i>=0 else -1)*(0,.1,.25,.5,.75,.9,.99,1.)[abs(i)],1)


def review(rows):
    a = [r["levels"][-1] for r in rows.values() if "levels" in r]
    b = [v for k,v in rows.items() if k.startswith("stop-")]
    return dict(chains=len(a),terminals=len(b),rejected=sum(not x["good"] for r in rows.values()
                for x in r.get("levels",[])),max_split=max(z["difference"] for z in a),
                budget=np.max([z["defects"] for z in a],axis=0).tolist(),
                flags=[] if len(a)==23 and len(b)==sum(DEPTH)+len(DEPTH) else ["coverage"])


if __name__=="__main__":
    run("observer-renew",PARTS,FILES,evaluate,review)
