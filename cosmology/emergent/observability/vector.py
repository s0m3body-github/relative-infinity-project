"""One fixed vector interaction. The inaccessible input is a relative preparation phase."""
import sys
import json
import unittest
from itertools import combinations
from pathlib import Path
import numpy as np
from scipy.fft import fft, ifft, fftfreq
from rip_queue.data import sha
from rip_queue.science import evidence, verdict
from synthesis.consolidation.shear.summarize import collect
from .matched import FLOOR, EPS, cost, onset, cover

AREA=Path(__file__).parent
RECIPE="observability-vector-run"


def mix(p):
    # exp(-i theta) on the upper branch of theta in [0,pi].
    s = np.sqrt(p*(1-p))
    return np.array([1-p-1j*s, p+1j*s])


def rhs(z,k,m,lam):
    r = z.real*z.real+z.imag*z.imag
    self_term = r.sum(axis=1)
    nonlinear = self_term[::-1,None,:]*z
    correction = lam*(r[0,1]-r[1,1])
    nonlinear[0,1] += correction*z[0,1]
    nonlinear[1,1] -= correction*z[1,1]
    motion = ifft(fft(z)*(1j*k))
    motion[0] *= -1
    return motion+1j*(nonlinear-m*z[::-1])


def run(j,delta,n,box,sub):
    a = .85
    p = j/8 if j<=8 else .5
    c = mix(p) if j!=9 else mix(p).conj()
    lam=1/3 if j!=10 else 0.
    centre = n*box
    x = np.arange(-centre,centre)/n
    k = 2*np.pi*fftfreq(len(x),1/n)
    w = np.sin(a)/np.cosh(x*np.sin(a)-.5j*a)
    raw = np.stack((w,w.conj()))
    z = raw[:,None,:]*c[None,:,None]
    pre_error = float(np.max(abs(z.sum(axis=1)-raw)))
    density_error = float(np.max(abs((abs(z)**2).sum(axis=(0,1))-2*abs(w)**2)))
    hidden = (z[0,0,centre]-z[0,1,centre])/w[centre]
    m = 1+delta*np.tanh(x/2)
    steps = n*sub
    dt = 1/steps
    data = []
    for i in range(steps+1):
        a1 = rhs(z,k,m,lam)
        if i%(steps//64)==0:
            power = np.abs(z)**2
            q = power.sum(axis=(0,2))/n
            den = power.sum(axis=(0,1))
            signal = z[:,:,centre].sum()
            if abs(signal)==0:
                raise ArithmeticError("lost phase tap")
            rate = -(a1[:,:,centre].sum()/signal).imag
            data.append([np.sum(x*den)/np.sum(den),rate/np.cos(a),abs(signal),q[0],q[1]])
        if i==steps:
            break
        a2 = rhs(z+.5*dt*a1,k,m,lam)
        a3 = rhs(z+.5*dt*a2,k,m,lam)
        a4 = rhs(z+dt*a3,k,m,lam)
        z += dt/6*(a1+2*a2+2*a3+a4)
    X,y,amp,left,right = np.array(data).T
    if not np.isfinite(data).all():
        raise ArithmeticError("nonfinite reading")
    return dict(p=p,lam=lam,n=n,box=box,sub=sub,delta=delta,initial=float(y[0]),
        pre_error=pre_error,density_error=density_error,difference_port=[float(hidden.real),float(hidden.imag)],
        tap=float(min(amp)/amp[0]),charge_error=float(max(max(abs(left-4*a*(1-p))),
        max(abs(right-4*a*p)),max(abs(left+right-4*a)))),X=X.tolist(),y=y.tolist())


def evaluate(rows,case,prior,flags):
    def row(j,g):
        return rows[f"{case}_{j}_{g}"]
    def contrast(i,j,g,key):
        return np.array(row(j,g)[key])-np.array(row(i,g)[key])
    def gap(i,j,key):
        ref = contrast(i,j,"s128",key)
        middle = contrast(i,j,"s64",key)
        coarse = contrast(i,j,"s32",key)
        changes = [abs(middle-ref),abs(contrast(i,j,"b128",key)-ref)]
        if (i,j)==(0,8):
            changes.append(abs(ref-np.array(prior[key]["signed"])))
        if {i,j}<={0,4,8}:
            changes.append(abs(ref-contrast(i,j,"t128",key)))
        err=4*np.maximum.reduce(changes)+FLOOR
        first,second = float(max(abs(coarse-middle))),float(max(abs(middle-ref)))
        good = valid and (second<first or max(first,second)<=FLOOR)
        return ref,err,good,[first,second]
    relevant = [v for k,v in rows.items() if k.startswith(case+"_")]
    limits = {key:max(v[key] for v in relevant) for key in ("pre_error","density_error","charge_error")}
    limits.update(min_tap=min(v["tap"] for v in relevant),
                  rate_error=max(abs(v["initial"]-1)*np.cos(.85) for v in relevant))
    valid=bool(max(limits[k] for k in ("rate_error","pre_error","density_error","charge_error"))<=1e-8
               and limits["min_tap"]>=.1)
    if not valid:
        flags.append(case+" signal gate")
    pairs,levels,controls,powers = {},{},{},{}
    for key,eps in EPS.items():
        edges = {}
        for i,j in combinations(range(9),2):
            d,u,good,conv = gap(i,j,key)
            D,U = np.maximum.accumulate(abs(d)),np.maximum.accumulate(u)
            certain=np.flatnonzero(D-U>2*eps)
            edges[f"{i}-{j}"]=dict(D=float(D[-1]),U=float(U[-1]),convergence=conv,
                first=int(certain[0]) if good and len(certain) else None,
                bits=cost(D[-1],U[-1],eps) if good else None)
        pairs[key]=edges
        distances=[v["D"] for v in edges.values()]
        radii=[v["U"] for v in edges.values()]
        arr=np.array([row(i,"s128")[key] for i in range(9)])
        radius=max(radii)/2
        ok = all(v["bits"]==int(key=="X") for v in edges.values())
        if not ok:
            flags.append(case+" "+key+" nine-state forecast")
        levels[key]=dict(min_gap=min(distances),max_gap=max(distances),largest_U=max(radii),
            forecast=ok,nominal=cover(arr,eps),lower=cover(arr,eps+radius),
            upper=cover(arr,eps-radius) if eps>radius else 9)
        for tag,i,j in (("conjugate",4,9),("off",0,10)):
            d,u,good,conv=gap(i,j,key)
            controls[tag+"_"+key]=dict(D=float(max(abs(d))),U=float(max(u)),
                    excess=float(max(abs(d)-u)),convergence=conv,valid=good)
            if (tag=="off" or key=="X") and (not good or np.any(abs(d)>u)):
                flags.append(case+" "+tag+" "+key)
    for j in range(1,9):
        x,u,good,_=gap(0,j,"X")
        ix=np.array([4,8,16])
        est,unc=x[ix]/(ix/64)**4,u[ix]/(ix/64)**4
        c=prior["onset"]["C"]
        pred=c*(j/8)**2
        check=onset(pred,est[:2],unc[:2])
        if not good:
            check["pass"]=None
        if check["pass"] is not True:
            flags.append(case+" onset "+str(j))
        powers[str(j)]=dict(C=pred,estimates=est.tolist(),bounds=unc.tolist(),
            linear_alternative=onset(c*j/8,est[:2],unc[:2]) if good else None,**check)
    return dict(limits=limits,levels=levels,pairs=pairs,controls=controls,powers=powers,
        records={str(j):row(j,"s128") for j in range(11)})


def main():
    recipe=AREA.parents[2]/"rip_queue"/"recipes"/(RECIPE+".json")
    grid=dict(part=json.loads(recipe.read_bytes())["parameters"]["part"]["choices"])
    sources={**{k:sha(AREA/k) for k in ("hidden-state.md","public_state_push.json","forecast.md",
        "matched_results.json","matched.py","vector.py","test_vector.py")},"recipe":sha(recipe)}
    if len(sys.argv)>1:
        key=sys.argv[1]
        case,i,g=key.split("_")
        try:
            row=run(int(i),.04 if case=="primary" else -.04,int(g[1:]),
                    48 if g[0]=="b" else 32,8 if g[0]=="t" else 4)
        except (ValueError,ArithmeticError) as e:
            row=dict(lost=str(e))
        evidence("reading",dict(parameters=dict(part=key),sources=sources,row=row))
        verdict("gap" if "lost" in row else "diagnostic")
        return
    jobs,inputs=collect(RECIPE,grid,lambda v:v["sources"]==sources)
    rows={k:jobs[k,]["row"] for k in grid["part"]}
    flags=[k for k,v in rows.items() if "lost" in v]
    prior=json.loads((AREA/"matched_results.json").read_bytes())["panels"]
    panels={} if flags else {k:evaluate(rows,k,prior[k],flags) for k in ("primary","reverse")}
    tests=unittest.TextTestRunner(verbosity=2).run(
        unittest.defaultTestLoader.loadTestsFromName(__package__+".test_vector"))
    if not tests.wasSuccessful():
        flags.append("tests")
    evidence("summary",dict(sources=sources,inputs=inputs,tests=tests.testsRun,flags=flags,
        failures=[str(v[0]) for v in tests.failures+tests.errors],panels=panels))
    verdict("gap" if flags else "diagnostic")


if __name__=="__main__":
    main()
