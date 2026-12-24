"""Direct momentum, energy and detector comparisons at fixed incident gradient."""
import json
from math import cos,sin,tan,pi
from pathlib import Path
import sys
import unittest
import numpy as np
from rip_queue.data import sha
from rip_queue.science import evidence,verdict
from synthesis.consolidation.shear.summarize import collect
from . import carrier as c

HERE = Path(__file__).parent
ROOT = HERE.parents[1]
NAME = "recurring-cosmos-universal-run"
RECIPE = ROOT/"rip_queue/recipes"/(NAME+".json")
GRID = dict(part=json.loads(RECIPE.read_bytes())["parameters"]["part"]["choices"])
SOURCES = {k:sha(HERE/k) for k in ("carrier.py","universal.py","test_universal.py",
                                   "universal.md","history_results.json","radar_results.json")}
SOURCES.update(recipe=sha(RECIPE),motion=sha(Path(c.motion.__file__)))
ANGLES = {"broad":.35,"first":.60,"second":.85,"hidden":pi/6}
ETAS = {"minus":-1.,"zero":0.,"quarter":.25,"half":.5,"one":1.}
SLOPES = {"weak":.0003,"strong":.0012}
MODES = ("fixed","passive","live")


def frozen(a,phi,eta):
    m,g = 1+phi,1+eta*phi
    alpha = a*g
    if not (0<alpha<pi/2 and m>0):
        raise ValueError("outside branch")
    return dict(mass=4*m*sin(alpha)/g,omega=m*cos(alpha),
                weight=1/m+eta/g*(alpha/tan(alpha)-1),
                clock=1/m-eta/g*alpha*tan(alpha))


def prepare(a,slope,eta,n,mode):
    x = np.arange(-64*n,64*n)/n
    f = slope*np.sign(x)*np.minimum(abs(x),64-abs(x))
    body = c.profile(x,a,1.,1.)
    z = np.stack((body,np.zeros_like(body)))
    return c.State(n,.5*c.OMEGA**2 if mode=="live" else 0.,eta,x,z,f,np.zeros_like(f))


def moments(s):
    z,h = s.z[0],1./s.n
    rho = abs(z)**2
    src = 2*(z[0].conj()*z[1]).real-s.eta*rho[0]*rho[1]
    grad = c.motion.derivative(s.phi,h)
    fields = c.motion.fields(z,h,0.,1+s.phi,1+s.eta*s.phi)
    energy = fields["E"]
    e,p = energy.sum()*h,fields["P"].sum()*h
    centre = (s.x*energy).sum()*h/e
    power = s.pi*src
    return dict(E=float(e),P=float(p),X=float(centre),velocity=float(p/e),
        dipole=float(((s.x-centre)*power).sum()*h/e),
        Q=float(fields["Q"].sum()*h),amount=float((s.x*fields["Q"]).sum()/fields["Q"].sum()),
        force=float(-(src*grad).sum()*h),power=float(power.sum()*h),
        edge=float(fields["Q"][abs(s.x)>56].sum()/fields["Q"].sum()))


def static_steps(s):
    z = s.z[0]
    basic = c.motion.stepper(s.n,0.,1+s.phi)
    def half(w):
        return w*np.exp(.5j*s.eta*s.phi/s.n*abs(w[::-1])**2)
    for _ in range(s.n//4):
        z = half(basic(half(z)))
    s.z[0] = z


def integral(values,step):
    return float((values[0]+values[-1]+4*sum(values[1:-1:2])+2*sum(values[2:-1:2]))*step/3)


def shot(a,slope,eta,n,mode,duration=24):
    s = prepare(a,slope,eta,n,mode)
    log = [moments(s)]
    for _ in range(duration*4):
        if mode=="fixed":
            static_steps(s)
        else:
            c.advance(s,n//4)
        log.append(moments(s))
    def both(key):
        v = [x[key] for x in log]
        return integral(v,.25),integral(v[::2],.5)
    impulse,old = both("force")
    work,w0 = both("power")
    transport,t0 = both("velocity")
    dipole,d0 = both("dipole")
    dx,dp,de,dq = [log[-1][k]-log[0][k] for k in ("X","P","E","amount")]
    return dict(launch=-log[0]["force"]/slope/log[0]["E"],E0=log[0]["E"],
        momentum=dp,X=dx,amount=dq,impulse=impulse,work=work,transport=transport,dipole=dipole,
        force_error=dp-impulse,energy_error=de-work,X_error=dx-transport-dipole,
        quadrature=max(abs(impulse-old),abs(work-w0),abs(transport-t0),abs(dipole-d0)),
        charge_error=max(abs(x["Q"]-log[0]["Q"]) for x in log),edge=max(x["edge"] for x in log))


def trial(key):
    body,g,mode,label,res = key.split("_")
    slope,a,eta = SLOPES[label],ANGLES[body],ETAS[g]
    plus,minus = [shot(a,i*slope,eta,int(res),mode) for i in (1,-1)]
    def odd(k):
        return (minus[k]-plus[k])/(2*slope)
    t = 24
    pulse = t if mode=="fixed" else sin(c.OMEGA*t)/c.OMEGA
    shift = t*t/2 if mode=="fixed" else (1-cos(c.OMEGA*t))/c.OMEGA**2
    normalized = {k:odd(k)/shift for k in ("X","amount","dipole","transport","X_error")}
    normalized.update(momentum=odd("momentum")/(pulse*plus["E0"]),
                      from_force=odd("impulse")/(pulse*plus["E0"]))
    return dict(positive=plus,negative=minus,normalized=normalized,point=frozen(a,0.,eta))


def history_check():
    old = json.loads((HERE/"history_results.json").read_bytes())
    radar = json.loads((HERE/"radar_results.json").read_bytes())
    if old["flags"] or len(old["groups"])!=135:
        raise ArithmeticError("prior study")
    times = {k:v for k,v in old["groups"].items() if k.startswith("time_")}
    pairs = {k:v for k,v in old["groups"].items() if k.startswith("pair_")}
    losses = {k:v["96"]["lost"] for k,v in times.items() if "lost" in v["96"]}
    null = max(row["max_change"] for k,v in pairs.items()
               if k.startswith("pair_24_") or "_fixed_" in k for row in v.values())
    first = old["early_all"]
    weak = [k for k in old["warnings"] if k.endswith("_96")]
    return dict(early=first,reverse=old["reverse"],missed=sorted(set(first)-set(old["reverse"])),
                lost=losses,approach=len(old["approach"]),warnings=weak,null=null,
                edge=[k for k in radar["warnings"] if k.endswith("_96")],
                delayed=[k for k in first if "events" in times[k]["96"] and
                         times[k]["96"]["events"]["first_fall"] is not None])


def summary():
    runs,inputs = collect(NAME,GRID,lambda x:x["sources"]==SOURCES)
    data,flags,contrasts = {},[],{}
    maxima = {}
    for key in GRID["part"]:
        row = runs[key,]["row"]
        data[key] = row
        for sign in ("positive","negative"):
            x = row[sign]
            for field in ("charge_error","force_error","energy_error","X_error","quadrature","edge"):
                maxima[field] = max(maxima.get(field,0.),abs(x[field]))
            if (x["charge_error"]>1.e-9 or abs(x["launch"]-row["point"]["weight"])>1.e-5
                or not all(np.isfinite(v) for v in x.values())):
                flags.append((key,sign))
    for k in GRID["part"]:
        if not (k.startswith("first_") and k.endswith("_96")):
            continue
        label = k[6:-3]
        def contrast(n):
            x,y = (data[f"{a}_{label}_{n}"] for a in ("first","second"))
            diff = {v:x["normalized"][v]-y["normalized"][v] for v in x["normalized"]}
            diff.update(prediction=x["point"]["weight"]-y["point"]["weight"],
                        clock=x["point"]["clock"]-y["point"]["clock"])
            return diff
        a,b,d = [contrast(n) for n in c.MESH]
        contrasts[label] = dict(fine=d,mid=b,coarse=a,delta={v:abs(d[v]-b[v]) for v in d})
    tests = unittest.TextTestRunner(verbosity=2).run(
        unittest.defaultTestLoader.loadTestsFromName(__package__+".test_universal"))
    if not tests.wasSuccessful():
        flags.append("tests")
    return dict(tests=tests.testsRun,sources=SOURCES,inputs=inputs,history=history_check(),
                flags=flags,maxima=maxima,contrasts=contrasts,rows=data)


if __name__=="__main__":
    if len(sys.argv)>1:
        key = sys.argv[1]
        evidence("reading",dict(parameters=dict(part=key),sources=SOURCES,row=trial(key)))
        verdict("diagnostic")
    else:
        results = summary()
        evidence("summary",results)
        verdict("gap" if results["flags"] else "diagnostic")
