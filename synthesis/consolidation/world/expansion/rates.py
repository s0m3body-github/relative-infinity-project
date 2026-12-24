"""Separate relative clock drift and additional active mass loss at fixed inputs."""
import json
from math import cos, sin, tau, fsum, sqrt
from pathlib import Path
import sys
import unittest
from rip_queue.data import sha
from rip_queue.science import evidence, verdict
from synthesis.consolidation.shear.summarize import collect

HERE = Path(__file__).parent
ROOT = HERE.parents[3]
SOL = ROOT/"gravity/spherical_collapse/shell_work"
CLK = ROOT/"cosmology/expansion_rate/acoustic/recombination/supplies/local_clocks"
DELAY = ROOT/"gravity/compact_binary/strong_fall/moving_shell/stress/delay"
NAME = "world-expansion-rates-run"
RECIPE = ROOT/"rip_queue/recipes"/(NAME+".json")
YEAR = 31557600
H0 = {"microwave":(67.19,.38),"local":(73.50,.81)}
SOURCES = {str(p.relative_to(ROOT)):sha(p) for p in [
    RECIPE,HERE/"rates.py",HERE/"protocol.md",HERE/"test_rates.py",
    HERE.parent/"status.json",HERE.parent/"reaction/matched.json",HERE.parent/"readings.py",
    DELAY/"results/galaxy.csv",DELAY/"results/archive.json",DELAY/"records.py",
    DELAY/"structure/j2222.json",DELAY.parent/"records.py",
    DELAY.parents[1]/"kick/radiation.py",ROOT/"gravity/compact_binary/j0651/records.py",
    ROOT/"cosmology/expansion_rate/README.md",
    *(CLK/p for p in ("records.py","weights.csv","bipm-windows.csv","clock-fits.json","interval-fits.json")),
    *(SOL/p for p in ("solar.py","results/comparison.json","data/neutrino.csv",
                     "data/omni.csv","data/ulysses.csv","data/irradiance.csv"))]}


def read(path):
    return json.loads(path.read_bytes())


GRID = dict(part=read(RECIPE)["parameters"]["part"]["choices"])
OLD = read(HERE.parent/"status.json")["results"]["rates"]["rows"]
MATCH = read(HERE.parent/"reaction/matched.json")["results"]


def hubble(y):
    return y*YEAR/(149597870.7*648000/(tau/2)*1e6)


H = {k+str(j):hubble(x+j*s) for k,(x,s) in H0.items() for j in (0,-2,2)}


def shift(period,D):
    return 2*D*period/YEAR


def allowed(p,band,scale):
    return sorted((x-p)/scale for x in band)


def intersection(ranges):
    lo,hi = max(x[0] for x in ranges),min(x[1] for x in ranges)
    return [lo,hi] if lo<=hi else None


def compare(p,obs,band):
    return dict(prediction=p,residual=[p-y for y in obs],inside=band[0]<=p<=band[1])


def average(e,q,n):
    # Eccentric anomaly samples in mu=a=1. dt/dE = r. Normalize each
    # perturbation to unit strength and keep them separate.
    loss,tide,torque = [],[],[]
    for i in range(n):
        u = tau*(i+.5)/n
        x,y = cos(u)-e,sqrt(1-e*e)*sin(u)
        r = 1-e*cos(u)
        dx,dy = -sin(u)/r,sqrt(1-e*e)*cos(u)/r
        loss.append(r*(-1+3/r))
        tide.append(-3*q*r*(x*dx+y*dy))
        torque.append(abs(x*y-y*x))
    return dict(loss=fsum(loss)/n,tide=fsum(tide)/n,torque=max(torque))


def clock():
    from cosmology.expansion_rate.acoustic.recombination.supplies.local_clocks import records as c
    earlier = read(CLK/"clock-fits.json")
    ext = read(CLK/"interval-fits.json")
    mu,se = c.clock_contrast()[0],sqrt(c.network_covariance()[0][0])
    data = {"matched":[mu,se]}
    data.update({k:[v["drift"],v["errors"][0]] for k,v in earlier["checks"].items()})
    data.update({k:[v["drift"],v["se"][0]] for k,v in ext["optical_to_cs"].items()})
    data.update({"era omit "+k:[v["drift"],v["se"]] for k,v in ext["one_lab_omitted_era_fit"].items()})
    def response(x,s):
        band = [x+sign*1.96*s for sign in (-1,1)]
        return dict(observed=x,se=s,C=[u*1.e-17 for u in band],band=band,
                    fixed=compare(0.,[x],band),relative={k:[u*1.e-17/h for u in band] for k,h in H.items()})
    errors = [abs(mu-earlier["bipm"]["drift"]),abs(se-earlier["bipm"]["errors"][0]),c.zero_leakage()]
    optical = [(float(r["start"])+float(r["end"])-2*58484)/730.5*w[0]
               for r,w in c.weighted_rows() if int(r["optical"])]
    errors.append(abs(fsum(optical)-1))
    rows = {k:response(*d) for k,d in data.items()}
    row = rows["matched"]
    return dict(rows=rows,windows=earlier["bipm"]["windows"],error=max(errors),
                linear={k:{str(sign):compare(sign*h*1e17,[mu],row["band"]) for sign in (-1,1)}
                        for k,h in H.items()})


def solar():
    from gravity.spherical_collapse.shell_work import solar as s
    previous = read(SOL/"results/comparison.json")["solar"]["rates"]
    fresh = s.solar_result()["rates"]
    errors,rows = [],{}
    for key,v in fresh.items():
        name = key.split("-")[-1]
        for tag in ("photon","neutrino","wind","predicted","standard","observed","orbit_se"):
            errors.append(abs(previous[key][tag]-v[tag]))
        y,e,p = v["observed"],v["orbit_se"],v["predicted"]
        band = [y+sign*1.96*e for sign in (-1,1)]
        nuisance = [*v["prediction_sensitivity"],v["rate_with_published_wind"]]
        change = v["ephemeris_change"] or 0.
        generous = [(min(nuisance)-band[1]-change)*1e-14,(max(nuisance)-band[0]+change)*1e-14]
        rows[name] = dict(data=v,band=band,zero=compare(p,[y],band),D=allowed(p,band,-1e14),
                          generous=generous,linear={k:compare(p-h*1e14,[y],band) for k,h in H.items()})
    return dict(rows=rows,error=max(errors),common=intersection([v["D"] for v in rows.values()]),
                generous=intersection([v["generous"] for v in rows.values()]))


def orbit(name):
    from gravity.compact_binary.strong_fall.moving_shell.stress.delay import records as d
    from gravity.compact_binary.strong_fall.moving_shell.stress import records as b
    if name in ("b1913","j1757"):
        (p,_),(e,_),_,_ = d.orbit(name)
    elif name=="j0651":
        return float(b.eclipses.reduction("journal")[2]),0.
    elif name=="j0737":
        p,e = b.AXES[2:4]
    elif name=="j2222":
        u = read(DELAY/"structure/j2222.json")
        p,e = u["days"][0],u["eccentricity"][0]
    else:
        p = dict(j1738=b.radiation.DAYS,j0348=b.PDAYS,j1012=.6046727138556)[name]
        e = 0.
    return float(p)*86400,float(e)


def limits(p,y,band,scale):
    return dict(**compare(p,y,band),D=allowed(p,band,scale),
                linear={k:compare(p+scale*h,y,band) for k,h in H.items()})


def binary(name):
    period,e = orbit(name)
    rows,err = {},[]
    for key,v in OLD.items():
        if not key.startswith(name+"-"):
            continue
        band = v["band"]
        scale = shift(period,1.)*(1e15 if v["unit"].startswith("fs") else 1e12)
        y = [z["observed"] for z in v["points"]]
        row = dict(scale=scale,band=band,unit=v["unit"],points=v["points"],original_range=v["range"])
        for law,d in v["central"].items():
            row[law] = limits(d["rate"],y,band,scale)
            if row[law]["residual"]!=d["residuals"] or row[law]["inside"]!=d["inside"]:
                raise ValueError(key)
        rows[key] = row
    if not rows:
        raise ValueError(name)
    for n in (256,1024,4096):
        for q in (-1.,-.55,0.,.5):
            z = average(e,q,n)
            err.extend([abs(z["loss"]-2.),abs(z["tide"]),z["torque"]])
    tide = {k:.55*(h*period/YEAR/tau)**2 for k,h in H.items()}
    extra = {}
    if name in ("j0737","j1757"):
        other = (MATCH["distance"]["markers"] if name=="j1757"
                 else {k:v for k,v in MATCH.items() if k not in ("distance","tests")})
        for label,x in other.items():
            extra[label] = {law:dict(zero=x["decision"],D=allowed(p,band,scale),prediction=p)
                            for law,p in x["prediction"].items()}
    return dict(period=period,e=e,rows=rows,extra=extra,tide=tide,error=max(err),
                scope="point-mass sensitivity" if name=="j0651" else "adiabatic")


def distance(key):
    from gravity.compact_binary.strong_fall.moving_shell.stress.delay import records as d
    _,mu,field = key.split("-")
    m,n = dict(central=(0,0),lowLow=(-1,-1),lowHigh=(-1,1),highLow=(1,-1),highHigh=(1,1))[mu]
    motion = (-4.46+.08*m,-2.8+1.2*n)
    z = MATCH["distance"]
    ref, = [v for v in z["scans"] if v["field"]==int(field) and list(motion)==v["motion"]]
    scale = shift(orbit("j1757")[0],1.)*1e15
    values = []
    for row,decision in zip(d.table("galaxy.csv"),ref["decisions"],strict=True):
        delta = d.kinematic(row,int(field),motion)
        bounds = [allowed(z["intrinsic"][law]+delta,z["band"],scale) for law in ("standard","stored")]
        check = tuple(a<=0<=b for a,b in bounds)
        if decision!=("neither","stored_only","gr_only","both")[2*int(check[0])+int(check[1])]:
            raise ArithmeticError("changed distance decision")
        values.append(bounds)
    return dict(ranges=values,error=0.)


def tests(previous=False):
    names = (["simulator.test_shell_work","simulator.test_clock_intervals","simulator.test_local_electron_clock",
              "synthesis.consolidation.world.reaction.test_matched"] if previous else [__package__+".test_rates"])
    result = unittest.TextTestRunner(verbosity=2).run(unittest.defaultTestLoader.loadTestsFromNames(names))
    return dict(tests=result.testsRun,error=0. if result.wasSuccessful() and not result.skipped else 1.)


def trial(key):
    if key in ("tests","previous"):
        return tests(key=="previous")
    if key=="clock":
        return clock()
    if key=="solar":
        return solar()
    if key.startswith("distance-"):
        return distance(key)
    return binary(key)


def score():
    data,ids = collect(NAME,GRID,lambda z:z["sources"]==SOURCES)
    rows = {k:v["row"] for (k,),v in data.items()}
    flags = [[k,v["error"]] for k,v in rows.items() if not 0<=v["error"]<1.e-8]
    if flags:
        return dict(flags=flags,inputs=ids,sources=SOURCES)
    c = rows.pop("clock")
    sun = rows.pop("solar")
    tests = {k:rows.pop(k)["tests"] for k in ("tests","previous")}
    if c["windows"]!=78 or sun["generous"] is None:
        raise ArithmeticError("control")
    intervals = [v for k in list(rows) if k.startswith("distance-") for v in rows.pop(k)["ranges"]]
    if len(intervals)!=6015 or {k for a in rows.values() for k in a["rows"]}!=set(OLD):
        raise ArithmeticError("missing inputs")
    positive = intersection([sun["generous"],[0.,max(H.values())]])
    if positive is None:
        raise ArithmeticError("solar sensitivity")
    decisions = {}
    for i,law in enumerate(("standard","reduced")):
        v = {k:z[law] for a in rows.values() for k,z in a["rows"].items()}
        keep = intersection([positive]+[p["D"] for p in v.values() if p["inside"]])
        rescue = {k:intersection([p["D"],keep]) if keep else None for k,p in v.items() if not p["inside"]}
        decisions[law] = dict(keep=keep,rescue=rescue,
                              zero=[k for k,p in v.items() if p["inside"]],
                              unit={q:[k for k,p in v.items() if p["linear"][q]["inside"]] for q in H},
                              distance=[sum(pair[i][0]<=d<=pair[i][1] for pair in intervals)
                                        for d in (0.,positive[1],H["microwave0"],H["local0"])],
                              projected={k:intersection([p[("standard","stored")[i]]["D"],positive])
                                         for k,p in rows["j0737"]["extra"].items()})
    return dict(flags=flags,inputs=ids,sources=SOURCES,tests=tests,H=H,solar=sun,clock=c,binaries=rows,
                positive=positive,decisions=decisions,solar_fraction={k:positive[1]/v for k,v in H.items()})


if __name__=="__main__":
    if len(sys.argv)>1:
        key = sys.argv[1]
        z = trial(key)
        evidence("reading",dict(parameters=dict(part=key),sources=SOURCES,row=z))
        fail = not 0<=z["error"]<1.e-8
    else:
        z = score()
        evidence("summary",z)
        fail = bool(z["flags"])
    verdict("gap" if fail else "diagnostic")
