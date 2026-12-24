"""Orbit, wave and closed pulse checks on the identical archived inputs."""
import json
from math import tau,pi
from pathlib import Path
import sys
import unittest

from rip_queue.data import sha
from rip_queue.science import evidence, verdict
from synthesis.consolidation.shear.summarize import collect
from synthesis.relativity.individual.tide import eccentric as old
from . import law

HERE = Path(__file__).parent
FILES = ("protocol.md","study.py","law.py","test_reaction.py","../world_inputs.json",
         "../crossing.json","../support.json","../edition.json")
SOURCES = {**old.SOURCES,**{f:sha(HERE/f) for f in FILES}}
DATA = json.loads((HERE.parent/"world_inputs.json").read_bytes())
NAMES = ("b1913","j1757","j0737","j2222","central","broad","inherited")
TARGETS = dict(zip(NAMES,("b1913-crossing-delay","j1757-crossing-delay","j0737-two-orbits",
                         "j2222-structured-radiation","j0651-central","j0651-broad_only",
                         "j0651-inherited"),strict=True))
LEVELS = (1024,8192,65536)
SYSTEMS = (*NAMES,"b1913long","j1757long")
POINTS = ("mm","ll","lh","hl","hh","lm","hm","ml","mh")
GRID = dict(part=["tests",*(f"{name}-{n}-{p}" for name in SYSTEMS for n in LEVELS
           for p in (POINTS if name[:5] in old.NAMES else ("mm",)))])


def preparation(name):
    obj = DATA["preparations"]["orbits"][TARGETS[name.removesuffix("long")]]
    a,b = obj["masses_s"]
    freq = tau/obj["period_s"]
    scale = ((a+b)*freq)**(1/3)
    eps = 2/5*(a*b/(a+b)**2)*scale**5
    delay = 2*scale
    if name.endswith("long"):
        delay = freq*old.entry(name[:5],"calibrated")["seconds"]
    return obj,eps,freq,delay


def run(part):
    if part=="tests":
        suite = unittest.defaultTestLoader.loadTestsFromName(__package__+".test_reaction")
        result = unittest.TextTestRunner().run(suite)
        return dict(tests=result.testsRun,ok=result.wasSuccessful(),pulse=law.pulse((3,4)))
    name,n,p = part.split("-")
    obj,_,_,d = preparation(name)
    e = obj["eccentricity"]
    if name[:5] in old.NAMES:
        entry = old.entry(name[:5],"calibrated" if name.endswith("long") else "crossing")
        _,E,_,D = old.settings(name[:5],entry)
        e = dict(m=e,l=float(E.low),h=float(E.high))[p[0]]
        d = dict(m=d,l=tau*float(D.low),h=tau*float(D.high))[p[1]]
    kinds = law.KINDS if p=="mm" else ("stored","inertial")
    return dict(e=e,d=d,rows={k:law.evaluate(e,d,k,int(n)) for k in kinds})


def forecast(name,raw):
    obj,eps,freq,lag = preparation(name)
    e = obj["eccentricity"]
    W,J,de = law.reference(e)
    target = DATA["checks"][TARGETS[name.removesuffix("long")]]
    label,obs,standard = target["observations"][0]
    def rates(r):
        dp = -3*tau*eps*W*r["work_ratio"]
        y = dp*obj["units"]+obj["external_correction"]
        return dict(**r,intrinsic_pdot=dp,forecast=y,residual=y-obs,
                    intrinsic_edot=eps*freq*r["de"],edot_from_energy_only=eps*freq*de*r["work_ratio"],
                    peri_deg_yr=eps*freq*r["de_y"]/e*(180/pi)*31557600 if e else None)
    return dict(preparation=obj,lag=lag,epsilon=eps,reading=label,unit=target["unit"],
                observation=obs,reference=standard,reference_residual=standard-obs,
                reference_edot=eps*freq*de,preview=target["expected"],
                predictions={k:rates(v) for k,v in raw.items()})


def score():
    data,ids = collect("world-reaction-run",GRID,lambda r:r["sources"]==SOURCES)
    rows = {k:v["row"] for (k,),v in data.items()}
    tests = rows.pop("tests")
    flags = [] if tests["ok"] else ["tests"]
    fine,peak,refine,vector = {},0,0,0
    for part,rec in rows.items():
        name,n,p = part.split("-")
        for kind,v in rec["rows"].items():
            if kind!="receiver":
                peak = max(peak,v["closure"])
                vector = max(vector,abs(v["de"]-v["de_vector"])/max(1.,abs(v["de"])))
            if int(n)==LEVELS[-1]:
                prev = rows[f"{name}-{LEVELS[-2]}-{p}"]["rows"][kind]
                refine = max(refine,*(abs(v[k]-prev[k]) for k in ("work_ratio","torque_ratio")))
        if int(n)==LEVELS[-1] and p=="mm":
            item = fine[name] = forecast(name,rec["rows"])
            predictions = item["predictions"]
            if abs(predictions["direct"]["forecast"]-item["reference"])>1.e-5:
                flags.append(name+" prompt control")
            signed = predictions["stored"]
            if name.endswith("long"):
                prior = json.loads((HERE.parent/"crossing.json").read_bytes())["results"]
                original = prior[name[:5]+"-calibrated-delay"]["forward"]
                if abs(signed["work_ratio"]-original["power"])>2.e-10 or original["outcome"]!="miss":
                    flags.append(name+" lost control")
            elif abs(signed["forecast"]-item["preview"])>1.e-6:
                flags.append(name+" preview")
            if name in old.NAMES and predictions["receiver"]["closure"]<1.e-6:
                flags.append(name+" adverse control")
    if peak>2.e-9 or refine>2.e-9 or vector>2.e-9:
        flags.append("numerical closure")
    return dict(sources=SOURCES,inputs=ids,flags=flags,tests=tests,peak_error=peak,
                refinement=refine,eccentricity_vector_error=vector,results=fine,grid=rows)


if __name__=="__main__":
    if len(sys.argv)>1:
        part = sys.argv[1]
        row = run(part)
        evidence("reading",dict(parameters=dict(part=part),sources=SOURCES,row=row))
        verdict("gap" if part=="tests" and not row["ok"] else "diagnostic")
    else:
        report = score()
        evidence("summary",report)
        verdict("gap" if report["flags"] else "diagnostic")
