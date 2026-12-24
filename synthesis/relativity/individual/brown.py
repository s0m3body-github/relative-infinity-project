"""Shared-star replay of the archived J0651 quarter, clock and moment of inertia."""
from fractions import Fraction as F
import io
import json
from math import factorial
from pathlib import Path
import sys
import unittest

import numpy as np
from scipy.stats import qmc
from gravity.compact_binary.strong_fall.moving_shell.stress.delay.structure.overlap.eclipse import clocks as c
from gravity.compact_binary.strong_fall.records import PI
from gravity.spherical_collapse.exterior.interval import I
from simulator import evidence as simulator,parity
from rip_queue.data import sha
from rip_queue.science import evidence,verdict
from synthesis.consolidation.shear.summarize import collect
from synthesis.relativity.parity import binary as b

HERE = Path(__file__).parent
CASE = "j0651-quarter-stellar-clock"
BOX = (*c.BROWN,(84.4,2.3))
PREPS = ("ideal","stage-survival")
SEEDS = [str(22122600+i) for i in range(12)]
GRID = dict(part=[*PREPS,"tests","fits",*SEEDS])
EC = c.J0651
EARLY,LATE,P,ELEVEN,_ = EC.reduction("journal")
EIGHT = EC.extended_calibration(P)[1]
FITS = sorted(b.RESULTS.glob("*-geometry.json"))
SOURCES = {p.name:sha(p) for p in (Path(__file__),HERE/"test_brown.py",HERE/"protocol.md",
           Path(c.__file__),Path(b.__file__),c.orbits.HERE/"data/kernels.json",
           Path(EC.__file__),Path(c.survey_record.__file__),*FITS)}


def band():
    return b.survey()


def same(r,prep):
    return (r["case"]==CASE and parity.fingerprint(r)==parity.baseline(prep)[1][CASE]
            and r["brown_optical_calibration"]==list(map(list,c.BROWN))
            and r["original_optical_calibration"]==list(map(list,c.BROAD))
            and r["frozen_delayed_fraction"]==.25 and r["spin_range"]==[0,1]
            and [r["metrics"]["observed_"+k] for k in ("low","high")]==band()
            and [r[k] for k in ("raw_count","usable","nights")]==[1475,1340,539]
            and len(EARLY)==4 and len(LATE)==11 and len(EIGHT["d"])==8
            and r["status"]==r["standard"]["status"]=="PASS")


def vector(rows,name):
    x,y,a,h,i = rows.T
    total = x+y
    omega = 2*np.pi/P
    axis = (EC.T_SUN*total/omega**2)**(1/3)/EC.R_SUN_SECONDS
    feedback = .6*total*(a*a/y+h*h/x)/axis**2
    if np.any((feedback<=0)|(feedback>=1)):
        raise ArithmeticError("spin feedback")
    ref = -1.e12*192*np.pi/5*(omega*EC.T_SUN)**(5/3)*x*y/total**(1/3)
    v = 299792.458*np.sin(np.deg2rad(i))*(omega*EC.T_SUN*total)**(1/3)
    signal = .75
    for m,other,r,key in zip((x,y),(y,x),(a,h),b.MATERIAL[name]):
        time = c.orbits.load(key)[3]*np.sqrt((EC.R_SUN_SECONDS*r)**3/(EC.T_SUN*m))
        signal = signal+.25*other/total*np.exp(-2j*omega*time)
    return ref,abs(signal)**2,feedback,v*y/total


def spin_window(ref,power,f,lo,hi):
    # Negative decay. The attenuated prediction sets the lower spin and GR the upper.
    if not (lo<hi<0 and np.all((power>0)&(power<=1))):
        raise ValueError("band or transfer")
    return np.maximum(0,(1-ref*power/hi)/f),np.minimum(1,(1-ref/lo)/f)


def scalar(state,spin,name):
    p = c.survey_point(P,state[:2],state[2:4],spin,.25,"rms",b.MATERIAL[name])
    lo,hi = band()
    return dict(rate=p["rate"],reference=p["reference"],power=p["power"],
                both=lo<=p["reference"]<=p["rate"]<=hi)


def gates(rows,k):
    mu,sd = np.array(BOX).T
    orig,err = np.array(c.BROAD).T
    margin = np.minimum.reduce([np.min(1-abs(rows-mu)/(2*sd),axis=1),
                    np.min(1-abs(rows[:,:4]-orig)/(2*err),axis=1),
                    1-abs(k-616.9)/10,1-abs(k-616.6)/27.8])
    return margin


def detail(state,spin,name):
    ref,q,f,k = vector(np.array([state]),name)
    low,high = spin_window(ref,q,f,*band())
    d = scalar(state,spin,name)
    if max(abs(d[a]-b0) for a,b0 in (("reference",ref[0]/(1-spin*f[0])),
                                     ("rate",q[0]*ref[0]/(1-spin*f[0]))))>1.e-9:
        raise ArithmeticError("analytic spin curve disagrees with archived model")
    d.update(state=state,spin=spin,k1=float(k[0]),optical=bool(gates(np.array([state]),k)[0]>=-1e-12),
             spin_intersection=[float(low[0]),float(high[0])] if low[0]<=high[0] else None)
    return d


def scan(seed):
    mu,sd = np.array(BOX).T
    u = qmc.Sobol(5,scramble=True,seed=int(seed)).random_base2(15)
    rows = mu+sd*(4*u-2)
    lo,hi = band()
    mid,width = (lo+hi)/2,(hi-lo)/2
    profiles = {}
    for name in b.MATERIAL:
        ref,q,f,k = vector(rows,name)
        margin = gates(rows,k)
        l,h = spin_window(ref,q,f,lo,hi)
        eligible = (l<=h)&(margin>=0)
        counts = dict(total=len(rows),optical=int((margin>=0).sum()),
            candidate=int(((q*ref>=lo)&(q*ref/(1-f)<=hi)).sum()),
            shared=int((l<=h).sum()),joint=int(eligible.sum()),
            joint_zero=int((eligible&(l==0)).sum()),joint_sync=int((eligible&(h==1)).sum()))
        winners = {}
        for tag,spin in (("zero",np.zeros_like(l)),("free",(l+h)/2)):
            allowed = eligible&(spin>=l)&(spin<=h)
            if not np.any(allowed):
                continue
            y = ref/(1-spin*f)
            score = np.minimum.reduce([margin,1-abs(y-mid)/width,1-abs(q*y-mid)/width])
            if tag=="free":
                score = np.minimum(score,2*np.minimum(spin,1-spin))
            j = int(np.argmax(np.where(allowed,score,-np.inf)))
            win = detail(rows[j].tolist(),float(spin[j]),name)
            if not win["both"] or not win["optical"]:
                raise ArithmeticError("shared-state replay failed")
            winners[tag] = dict(seed=seed,index=j,margin=float(score[j]),**win)
        profiles[name] = dict(counts=counts,winners=winners)
    return profiles


def clocks(rate):
    d = {}
    for label,cal in (("eight",EIGHT),("eleven",ELEVEN)):
        result = EC.evaluate(cal,rate*1e-12,0)
        d[label] = {k:result[k] for k in ("joint_square","threshold","residuals_s")}
    return d


def original(prep):
    r = simulator.evaluate(prep,CASE)[0]
    if not same(r,prep) or parity.alternate_controls(r)[0][1:]!=(False,True):
        raise ValueError("preserve original calibration miss")
    old = r["prior_prompt_witness"]
    if old["masses"]!=[.277,.52] or old["spin"]!=0 or old["radii"]!=[EC.R1,EC.R2]:
        raise ValueError("old prompt witness changed")
    fixed = {}
    for label,pair in (("inherited",old["masses"]),("central",[.247,.49]),("upper",[.277,.53])):
        state = [*pair,EC.R1,EC.R2,84.4]
        fixed[label] = {name:[detail(state,spin,name) for spin in (0,1)] for name in b.MATERIAL}
    if not band()[0]<=old["reference"]<=band()[1] or r["brown_compressed_enclosure"][0]<=band()[1]:
        raise ValueError("old conclusion changed")
    a,k,z = b.quadratic(ELEVEN)
    if b.interval(ELEVEN) is not None or not b.interval(EIGHT)[0]<band()[0]<band()[1]<b.interval(EIGHT)[1]:
        raise ValueError("arrival consistency")
    return dict(survey=band(),period=P,observed=r["comparison"]["points"][0]["observed"],
           eight=b.interval(EIGHT),eleven_minimum=z-k*k/(4*a),eleven_threshold=EC.THRESHOLD[11],
           original={k:r[k] for k in ("raw_count","usable","nights","bootstrap","sensitivity_shift",
                     "brown_compressed_enclosure","witness","brown_mass_junction","prior_prompt_witness",
                     "brown_optical_calibration","original_optical_calibration","spin_range")},
           fixed=fixed,profile_rms={k:c.orbits.load(k)[3] for k in ("577","581","582","compact","secondary")})


def geometry():
    fits = {}
    if len(FITS)!=10:
        raise ValueError("optical variants")
    for path in FITS:
        best = json.loads(path.read_text())["best"]
        z = best["theta"]
        state = b.geometry(z[9],best["k2"],*z[:3])
        fits[path.stem.removesuffix("-geometry")] = dict(
            at_zero=detail(state,0,"577"),at_sync=detail(state,1,"577"),photometric_k2=best["k2"])
    return dict(optical_period=b.P,fits=fits)


def cbrt(x):
    def lower(value):
        if not 0<value<1:
            raise ValueError("cube root domain")
        a,h = F(0),F(1)
        for _ in range(102):
            y=(a+h)/2
            if y**3<=value:
                a=y
            else:
                h=y
        return a,h
    return I(lower(x.low)[0],lower(x.high)[1])


def cos_bound(x):
    m = max(abs(x.low),abs(x.high))
    error = m**21/factorial(21)
    out = I(1)
    for j in range(20,1,-2):
        out = 1-out*x*x/(j*(j-1))
    return out+I(-error,error)


def enclose(state,spin,step):
    # The binary64 archived clock period, RMS values and T_sun are fixed inputs.
    box = [I(F(float(v)))+I(-step,step)*F(str(e)) for v,(_,e) in zip(state,BOX)]
    s = I(F(spin))+(I(-step,step)/2 if spin else 0)
    x,y,a,h,i = box
    m = x+y
    r = F(695700000,299792458)
    omega = 2*PI/F(P)
    t = F(EC.T_SUN)
    axis = cbrt(m*t/(omega*omega))/r
    f = F(3,5)*m*(a*a/y+h*h/x)/(axis*axis)
    root = cbrt(omega*t)
    ref = -10**12*192*PI/5*root*root*root*root*root*x*y/cbrt(m)/(1-s*f)
    angles = [2*omega*F(c.orbits.load(name)[3])*(v*v*v*(r**3)/(mass*t)).sqrt()
              for v,mass,name in zip((a,h),(x,y),c.orbits.ECLIPSE)]
    u,v = angles
    power = (1-F(3,8)*(y*(1-cos_bound(u))+x*(1-cos_bound(v)))/m
             -x*y*(1-cos_bound(u-v))/(8*m*m))
    k1 = F(299792458,1000)*omega*axis*r*y/m*cos_bound((90-i)*PI/180)
    return dict(reference=ref,rate=ref*power,k1=k1,spin=s,power=power,
                **dict(zip(("m1","m2","r1","r2","inclination"),box)))


def certify(win):
    for n in (10,20,50,100,200,500,1000,10000,100000):
        z = enclose(win["state"],win["spin"],F(1,n))
        def inside(key,lo,hi):
            return lo<=z[key].low<=z[key].high<=hi
        valid = all(inside(key,F(str(v))-2*F(str(e)),F(str(v))+2*F(str(e)))
                    for cal in (BOX,c.BROAD)
                    for key,(v,e) in zip(("m1","m2","r1","r2","inclination"),cal))
        if (valid and inside("spin",0,1) and inside("k1",F("606.9"),F("626.9"))
                and inside("k1",F("588.8"),F("644.4"))
                and all(inside(key,*map(F,band())) for key in ("reference","rate"))):
            return dict(step=str(F(1,n)),bounds={k:[float(v.low),float(v.high)] for k,v in z.items()},
                        dyadic96={k:[v.a,v.b] for k,v in z.items()})
    raise ArithmeticError("no finite common box")


def trial(part):
    if part in PREPS:
        return original(part)
    if part=="fits":
        return geometry()
    if part=="tests":
        log = io.StringIO()
        suite = unittest.defaultTestLoader.loadTestsFromName("synthesis.relativity.individual.test_brown")
        run = unittest.TextTestRunner(stream=log).run(suite)
        if not run.wasSuccessful():
            raise ArithmeticError(log.getvalue())
        return dict(tests=run.testsRun)
    return scan(part)


def compare_preparations(a,b):
    differences = []

    def visit(x,y,path):
        if type(x) is not type(y):
            raise ValueError(f"type at {path}")
        if isinstance(x,dict) and x.keys()==y.keys():
            for k in x:
                visit(x[k],y[k],path+(k,))
        elif isinstance(x,list) and len(x)==len(y):
            for k,v in enumerate(x):
                visit(v,y[k],path+(k,))
        elif x!=y:
            derived = (path==("eleven_minimum",) or path[:-1]==("eight",) or
                       (len(path)==6 and path[0]=="fixed" and path[-2]=="spin_intersection"))
            if not (derived and type(x) is float and abs(x-y)<=1e-12):
                raise ValueError(f"preparation mismatch at {path}")
            differences.append(dict(path=path,ideal=x,stage_survival=y,absolute=abs(x-y)))
    visit(a,b,())
    return differences


def summarize(rows):
    differences = compare_preparations(rows["ideal"],rows["stage-survival"])
    result = {}
    for name in b.MATERIAL:
        pts = [rows[k][name] for k in SEEDS]
        counts = {m:sum(r["counts"][m] for r in pts) for m in pts[0]["counts"]}
        winners = {}
        for tag in ("zero","free"):
            best = max((r["winners"][tag] for r in pts if tag in r["winners"]),
                       key=lambda z:z["margin"],default=None)
            if best is None:
                continue
            if name=="577":
                best["box"] = certify(best)
                state,spin = best["state"],best["spin"]
                best["clocks"] = {k:clocks(best[k]) for k in ("rate","reference")}
                best["signed"] = {k:best[k]-rows["ideal"]["observed"] for k in ("rate","reference")}
                best["same_inputs"] = {m:scalar(state,spin,m) for m in b.MATERIAL}
                best["spectrum"] = c.survey_point(P,state[:2],state[2:4],spin,.25,"spectrum",c.orbits.ECLIPSE)
                if any(v["eight"]["joint_square"]>EC.THRESHOLD[8] or
                       v["eleven"]["joint_square"]<=EC.THRESHOLD[11] for v in best["clocks"].values()):
                    raise ArithmeticError("arrival decisions")
            winners[tag]=best
        result[name]=dict(counts=counts,winners=winners)
    if result["common"]["counts"]["candidate"] or b.MATERIAL["577"]!=c.orbits.ECLIPSE:
        raise ArithmeticError("original exclusion or primary profile")
    return dict(sources=SOURCES,original=rows["ideal"],tests=rows["tests"],preparations=PREPS,
                cpu_differences=differences,
                optics=rows["fits"],seeds=SEEDS,profiles=result,
                conditional_witness=bool(result["577"]["winners"]))


if __name__=="__main__":
    if len(sys.argv)>1:
        part = sys.argv[1]
        evidence("reading",dict(parameters=dict(part=part),sources=SOURCES,row=trial(part)))
        verdict("diagnostic")
    else:
        # Accept the first, already finished set of 16 trials under its original
        # source digest. All inputs, tests and model files must still match.
        original_sources = {**SOURCES,"brown.py":"b25eeeec67145b5697f39dccf5572b8cb4d2084484037083c927488d13cbb296"}
        packets,ids = collect("individual-brown-run",GRID,lambda r:r["sources"] in (SOURCES,original_sources))
        first = packets[PREPS[0],]["sources"]
        if any(r["sources"]!=first for r in packets.values()):
            raise ValueError("mixed revisions")
        suite = unittest.defaultTestLoader.loadTestsFromName("synthesis.relativity.individual.test_brown_merge")
        if not unittest.TextTestRunner().run(suite).wasSuccessful():
            raise ArithmeticError("reduction controls")
        result = summarize({k:packets[k,]["row"] for k in GRID["part"]})
        evidence("summary",dict(inputs=ids,trial_sources=first,**result))
        verdict("pass" if result["conditional_witness"] else "gap")
