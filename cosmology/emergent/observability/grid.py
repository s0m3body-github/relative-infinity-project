"""Compare single-copy spacing with a two-copy exchange of internal components."""
from pathlib import Path
import math
import sys
import unittest
import numpy as np
from rip_queue.data import sha
from rip_queue.parallel_reductions import parents
from rip_queue.science import evidence, verdict
from . import grid_fd, vector

AREA = Path(__file__).parent
RECIPE = "observability-grid-run"
FAMILIES = {"uniform":1/3, "radius":1/3, "angle":1/3, "weak":.18, "strong":.48, "null":0.}
SOLVERS = {"fft32":(32,4), "fft64":(64,8), "fine":(64,16), "fd":(128,16)}
TIMES = (1/256, 1/128, 1/64)
ANGLE = math.pi/24


def layout(family,m):
    j = np.arange(2*m)
    p = np.minimum(j,2*m-j)/m
    if family=="radius":
        p = p**(2/3)
    elif family!="uniform":
        p = (1-np.cos(math.pi*p))/2
    return p,np.where(j>m,-1,1)*np.sqrt(p*(1-p))


def difference(z):
    d = z-np.roll(z,len(z)//2)
    return 2*d.real+1j*d.imag


def inverse(y, allowance):
    norm = abs(y)
    if np.min(norm)<=allowance:
        return None
    return norm,(1+y.imag/norm)/2,-y.real/(2*norm)


def minimum(z,circle=False):
    a = np.reshape(z,(len(z),-1))
    i,j = np.triu_indices(len(z),k=1)
    d = a[i]-a[j]
    gaps = abs(d) if circle else np.maximum(abs(d.real),abs(d.imag))
    v = gaps.max(axis=1)
    k = np.argmin(v)
    return float(v[k]),[int(i[k]),int(j[k])]


def separation(gap,err,eps):
    if gap-err>2*eps:
        return "disjoint"
    return "overlap" if gap+err<=2*eps else "open"


def fourier(p,h,lam,b,n,steps,T):
    x = np.arange(-32*n,32*n)/n
    k = 2*np.pi*np.fft.fftfreq(x.size,1/n)
    w = np.sin(.85)/np.cosh(x*np.sin(.85)-.425j)
    cb,sb = np.cos(b),np.sin(b)
    ports = np.stack([cb*w+sb*w.conj(),cb*w.conj()-sb*w])
    z = ports[:,None,:]*np.array([1-p-1j*h,p+1j*h])[None,:,None]
    dt = T/steps
    def read():
        u,v = z[:,:,32*n].sum(axis=1)
        if min(abs(u),abs(v)) < .05:
            raise ArithmeticError("dark port")
        return u/v
    def rhs(a):
        return vector.rhs(a,k,1.,lam)
    ratio = read()
    values = []
    for i in range(1,steps+1):
        a = rhs(z)
        c = rhs(z+.5*dt*a)
        d = rhs(z+.5*dt*c)
        e = rhs(z+dt*d)
        z += dt/6*(a+2*c+2*d+e)
        if i in (steps//4,steps//2,steps):
            values.append(np.log(read()/ratio))
    return np.array(values)


def trial(part):
    family,sign,solver = part.split("_")
    p,h = layout(family,64)
    lam = FAMILIES[family]
    angle = ANGLE if sign=="up" else -ANGLE
    n,steps = SOLVERS[solver]
    fun = grid_fd.measure if solver=="fd" else fourier
    samples = np.stack([fun(a,b,lam,angle,n,steps,TIMES[-1]) for a,b in zip(p,h)])
    if not np.all(np.isfinite(samples)) or np.max(abs(samples.imag))>np.pi/2:
        raise ArithmeticError("nonfinite reading or phase branch")
    return dict(p=p.tolist(),h=h.tolist(),lam=lam,b=angle,real=samples.real.tolist(),
                imag=samples.imag.tolist(),n=n,steps=steps)


def compare(rows,family,sign,index):
    packets = {k:rows[f"{family}_{sign}_{k}"] for k in SOLVERS}
    a = packets["fine"]
    z = {k:(np.array(v["real"])+1j*np.array(v["imag"]))[:,index] for k,v in packets.items()}
    y = z["fine"]
    diffs = {k:float(max(np.max(abs((v-y).real)),np.max(abs((v-y).imag))))
             for k,v in z.items() if k!="fine"}
    err = 4*max(diffs.values())+2e-13
    lam,t = a["lam"],TIMES[index]
    jt = 4*(1-math.cos(.85))*math.sin(2*a["b"])*t
    answer = dict(raw_error=err,defects=diffs,grids={})
    paired = family not in ("uniform","radius")
    if paired:
        D = difference(y)/(2*jt)
        delta = math.sqrt(5)*err/abs(jt)
        est = inverse(D,delta)
        answer.update(delta=delta,abstain=est is None,max_radius=float(np.max(abs(D))))
        if est is not None:
            l,p,h = est
            answer.update(lam_error=float(np.max(abs(l-lam))),state_allowance=float(delta/l.min()),
                          p_error=float(np.max(abs(p-a["p"]))),h_error=float(np.max(abs(h-a["h"]))))
    for m in (8,16,32,64):
        v = y[::64//m]
        raw = np.stack([v,np.roll(v,m)],axis=1) if paired else v
        gap,pair = minimum(raw)
        info = dict(gap=gap,pair=pair,low=max(0.,gap-2*err),high=gap+2*err,
                    raw_status=separation(gap,2*err,1e-6))
        if paired:
            circle,pair2 = minimum(D[::64//m],circle=True)
            info.update(circle=circle,circle_pair=pair2,ideal=2*lam*math.sin(math.pi/(2*m)))
        else:
            info.update(normalized_low=info["low"]/(2*abs(jt)*lam),
                        normalized=gap/(2*abs(jt)*lam))
        answer["grids"][str(m)] = info
    return answer


def assess(panels):
    flags = []
    for sign in ("up","down"):
        uniform = panels["uniform_"+sign][0]
        radius = panels["radius_"+sign][0]
        for m,g in radius["grids"].items():
            baseline = uniform["grids"][m]
            g["safe_ratio"] = g["low"]/baseline["high"]
            if g["safe_ratio"]<=1.5 or g["normalized_low"]<.98/(math.sqrt(2)*int(m)):
                flags.append("radius_"+sign+"_"+m)
        for family in ("angle","weak","strong","null"):
            key = family+"_"+sign
            panel = panels[key][0]
            delta = panel["delta"]
            if family=="null":
                if panel["max_radius"]+delta>=1e-7 or not panel["abstain"]:
                    flags.append(key)
                continue
            if (panel["abstain"] or panel["lam_error"]+delta>=.01 or
                max(panel["p_error"],panel["h_error"])+panel["state_allowance"]>=.02):
                flags.append(key+"_inverse")
            for m,g in panel["grids"].items():
                if abs(g["circle"]-g["ideal"])+2*delta>.02*g["ideal"]:
                    flags.append(key+"_gap_"+m)
    return flags


def reduce_trials():
    packets, inputs = parents(RECIPE)
    rows = {p["part"]:files["reading.json"] for p,files in packets}
    keys = [(a,b) for a in FAMILIES for b in ("up","down")]
    flags = [k for k in (f"{a}_{b}_{m}" for a,b in keys for m in SOLVERS)
             if k not in rows or "lost" in rows[k]]
    panels = {}
    if not flags:
        panels = {a+"_"+b:[compare(rows,a,b,i) for i in range(3)] for a,b in keys}
        flags = assess(panels)
    suites = [__package__+".test_"+k for k in ("grid","pulse","threshold","vector")]
    tests = unittest.TextTestRunner().run(unittest.defaultTestLoader.loadTestsFromNames(suites))
    if not tests.wasSuccessful():
        flags.append("tests")
    files = ("grid.py","test_grid.py","grid_fd.py","vector.py","grid-forecast.md","public_grid_push.json")
    evidence("summary",dict(flags=flags,panels=panels,inputs=inputs,rows=rows,times=TIMES,
             tests=tests.testsRun,failures=[str(v[0]) for v in tests.failures+tests.errors],
             sources={f:sha(AREA/f) for f in files}))
    verdict("gap" if flags else "diagnostic")


if __name__=="__main__":
    if len(sys.argv)==1:
        reduce_trials()
    else:
        try:
            with np.errstate(over="raise",invalid="raise",divide="raise"):
                row = trial(sys.argv[1])
        except (ValueError,ArithmeticError) as err:
            row = dict(lost=str(err))
        evidence("reading",row)
        verdict("gap" if "lost" in row else "diagnostic")
