"""Controls added after the initial fifth-order test, with the original traces fixed."""
import sys
import json
import unittest
import numpy as np
from rip_queue.data import sha
from rip_queue.parallel_reductions import parents
from rip_queue.science import evidence, verdict
from . import weak, rotor, aperture, local, bridge

TASKS = ["wide0","wide1","box0","box1","rest0","rest1","plus1","minus1","half0_fine","half1_fine","half0_space","half1_space","half0_time","half1_time","half0_fd","half1_fd"]


def sources():
    return {**weak.sources(),**{k:sha(local.AREA/k) for k in (
        "pilot-forecast.md","public_pilot_push.json","weak_results.json","exchange.py","test_exchange.py")}}


def half(n,N,b,fd):
    m = weak.Current(n,N,b,"both",.5,fd)
    m.left = 1/6
    m.args = (*m.args[:-1],1/6)
    return m


def undriven(model,x,j,b):
    # At f=0, linearizing in A leaves matter and rotor variations zero.
    # Integrate the exact remaining linear subsystem along numerical resting matter.
    n = model.n
    a = bridge.coeff(2*j)[:,None]
    u,v,f,p,q,s = local.prepare(x,"p0")
    u,v = a*u[:1],a*v[:1]
    y = (u,v,f,p,q/3,s)
    phi = x*0+np.pi/2
    op = model.ops
    def rhs(y):
        u,v,F,p,Q,s = y
        R = rotor.coupling(u,v,phi)[0]
        du,dv = model.rhs((u,v,f,f,f,f,phi,f))[:2]
        lap = np.fft.ifft(op.d2*np.fft.fft(F)).real
        return du,dv,p,lap-2.25*F-Q-F*R,s,-Q-F
    dt = 1/(2*n)
    samples,defects = [],[]
    for i in range(12*n+1):
        if i%(n//4)==0:
            samples.append([y[4][25*n],y[5][25*n]])
            z = np.exp(-1j*np.cos(.85)*i*dt)
            defects.append([abs(y[0]-u*z).max(),abs(y[1]-v*z).max(),
                            abs(rotor.coupling(y[0],y[1],phi)[0]).max()])
        if i==12*n:
            break
        rates,t = [],y
        for frac in (.5,.5,1.,0.):
            r = rhs(t)
            rates.append(r)
            t = tuple(a+dt*frac*z for a,z in zip(y,r))
        y = tuple(a+dt*(d+2*e+2*h+k)/6 for a,d,e,h,k in zip(y,*rates))
    return dict(samples=samples,defects=np.max(defects,axis=0).tolist(),blocked=[],dark=False)


def trial(part):
    head,_,method = part.partition("_")
    code,b = head[:-1],int(head[-1])
    method = method or ("fd" if code=="wide" else "fine")
    op,n,sub,L = rotor.METHODS[method].split("_")
    n,sub,L = int(n),int(sub),32 if code=="box" else int(L)
    dtype = np.longdouble if code=="wide" else np.float64
    x = np.arange(-L*n,L*n,dtype=dtype)/n
    law = "first" if code in ("plus","minus") else "second"
    m = (half(n,len(x),b,op=="fd") if code=="half"
         else weak.Current(n,len(x),b,law,.5,op=="fd"))
    phi = np.pi/2+weak.ANGLES.get(code,0.)
    def run(j):
        if code=="rest":
            return undriven(m,x,j,b)
        return weak.shot(m,x,j,(np.full_like(x,phi),x*0),phi,sub,.375)[0]
    rows = [run(j) for j in (4,12)]
    signal = np.diff(np.asarray([r["samples"] for r in rows])[:,:,:2],axis=0)[0]
    # Subtract at the integration precision before reducing for JSON.
    result = dict(rows=rows,signal=(-signal).astype(float).tolist(),part=part,sources=sources(),
                  mantissa=int(np.finfo(signal.dtype).nmant),invalid=any(r["blocked"] for r in rows),
                  tap=any(r["dark"] for r in rows))
    return json.loads(json.dumps(result,default=float))


def reduce_trials():
    packets,ids = parents("observability-exchange-run")
    archive = json.loads((local.AREA/"weak_results.json").read_bytes())["results"]
    table,flags = {},[]
    for p,f in packets:
        key,row = p["part"],f["reading.json"]
        table[key] = row
        if "lost" in row:
            flags.append(key+" lost")
            continue
        if row["sources"]!=sources() or key!=row["part"]:
            raise ValueError(key)
        head = key.split("_")[0]
        code,b = head[:-1],head[-1]
        delta = np.array(row["signal"])
        tol = 1.e-12
        if code in ("plus","minus","wide","box"):
            angle = {"plus":"minus","minus":"plus"}.get(code,"zero")
            ref = archive[b+"_2_2_second_"+angle]
            delta -= (1 if angle=="zero" else -1)*np.array(ref["trace"])
            if angle=="zero":
                tol = ref["error"]
        row["defect"] = float(abs(delta).max())
        row["allowed"] = tol
        if row["defect"]>tol or row["invalid"] or row["tap"]:
            flags.append(key)
        if code=="wide" and row["mantissa"]<=52:
            flags.append(key+" precision")
        if code=="rest" and max(max(r["defects"]) for r in row["rows"])>1.e-6:
            flags.append(key+" rest")
        del row["sources"]
    assert set(table)==set(TASKS)
    suite = unittest.defaultTestLoader.loadTestsFromNames(
        [__package__+".test_"+k for k in ("weak","exchange")])
    result = unittest.TextTestRunner(verbosity=2).run(suite)
    if not result.wasSuccessful():
        flags.append("tests")
    evidence("summary",dict(sources=sources(),inputs=ids,rows=table,flags=flags,tests=result.testsRun,
                             failures=[str(v[0]) for v in result.errors+result.failures]))
    verdict("gap" if flags else "diagnostic")


if __name__=="__main__":
    if len(sys.argv)>1:
        aperture.run_trial(trial)
    else:
        reduce_trials()
