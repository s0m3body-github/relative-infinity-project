"""Fixed instrument adapters for the reduced world. The old register stays read-only."""
from collections import Counter
from fractions import Fraction as F
import hashlib
import json
from math import hypot, sqrt
from pathlib import Path
import sys
import unittest

from gravity.compact_binary.strong_fall.moving_shell.stress import records as binaries
from gravity.compact_binary.strong_fall.moving_shell.stress.delay.structure import study
from gravity.material_universality.charged_binding.hydrogen_continuum import records as continuum
from gravity.material_universality.charged_binding.rydberg_transport import records as rydberg
from gravity.solar_deflection import records as eclipse
from rip_queue.data import sha
from rip_queue.science import evidence, verdict
from simulator import evidence as simulator, parity, world
from synthesis.consolidation.shear.summarize import collect
from synthesis.relativity.individual import shadow
from synthesis.relativity.individual.tide import coverage
from synthesis.relativity.parity import clocks
from . import circular, crossing

HERE = Path(__file__).parent
PREPS = ("ideal","stage-survival")
C = 299792458
G = {
    "clocks": ("capture-mass-energy","raised-clock","gravity-probe-a-clock","pound-snider-stationary-shift"),
    "redshift": ("boulder-strontium-clock-gradient","madison-strontium-clock-gradient"),
    "atoms": ("hydrogen-optical-season","hydrogen-maser-caesium-season","galileo-hydrogen-redshift",
              "hydrogen-6p-seasonal-lines"),
    "lines": ("hydrogen-circular-ramsey-dates","hydrogen-3s-low-pressure-repeat",
              "hydrogen-8s-8d-repetition","hydrogen-8d-seasonal-line","solar-hydrogen-continuum-window"),
    "solar": ("solar-eclipse-deflection","solar-eclipse-star-shifts"),
    "mercury": ("mercury-perihelion","mercury-range"),
    "shadow": ("sgr-a-shadow-size","m87-ratio-exchange-shadow"),
    "spectra": ("j1738-directional-radiation","j0348-spectrum-decay"),
    "distant": ("j1012-load-vlbi","j1012-load-epta","j2222-structured-radiation"),
    "pulsars": ("b1913-crossing-delay","j1757-crossing-delay"),
    "arrivals": ("j0651-directional-eclipse","j0651-overlap-arrivals"),
    "survey": ("j0651-quarter-stellar-clock","j0651-load-radiation"),
    "structure": ("j0651-structured-radiation",),
    "overlap": ("j0651-overlap-radiation",)
}
GRID = dict(part=["tests","control","laboratory",*(p+"."+k for p in PREPS for k in G)])
FILES = [HERE/f for f in ("readings.py","test_readings.py","protocol.md","circular.py","crossing.py",
                            "circular.json","crossing.json","regression.json")]
SOURCES = {str(p.absolute().relative_to(HERE.parents[2])):sha(p) for p in
           [*FILES,Path(world.__file__),Path(simulator.__file__),Path(parity.__file__),
            Path(clocks.__file__),coverage.HERE/"coverage.json",coverage.original.LEDGER]}


def archive(name):
    return json.loads((HERE/(name+".json")).read_bytes())


def registered(prep,case):
    row, = simulator.evaluate(prep,case)
    if case=="j1012-load-epta":
        # A shared failure has no entry in the GR-pass register. Pin the full
        # report from the original all-case measurement job instead.
        raw = json.dumps(json.loads(json.dumps(row)),sort_keys=True,allow_nan=False,separators=(",",":"))
        if hashlib.sha256(raw.encode()).hexdigest()!="3a900470c2528c3da001a1384bbb54dd564d21668eff7866cf92737f20bf7ff5":
            raise ValueError("EPTA calibration or adverse result changed")
    elif parity.fingerprint(row)!=parity.baseline(prep)[1][case]:
        raise ValueError(f"{prep} {case} changed calibration or criterion")
    return row


def weak():
    # Exact rational differences before rounding. O(h) terms < 10^-24.
    h = F(1,2**90)
    f = world.Frame(h)
    lapse = f.rod*f.speed
    potential = float((1-lapse)/h)
    gamma = float((f.rod-1)/h)
    beta = float((lapse*lapse-1+2*h)/(2*h*h))
    kinetic = -2*world.Frame(0).shift_from(world.Frame(0),beta=2.**-40)*2**80
    if kinetic!=potential:
        raise ArithmeticError("the tracked rocket templates cannot be combined")
    return potential,beta,gamma


def lift():
    # Convert the prescribed areal radii to isotropic coordinates before subtraction.
    R = F(6371000)
    mass = F("9.80")*R**2/C**2
    def location(r):
        x = mass/r
        u = x
        for _ in range(4):
            u = x*world.Frame(u).rod
        return world.Frame(u)
    return 1.e17*location(R+F(".33")).shift_from(location(R))


def mass_ratio():
    # E''(p=0) from E², evaluated without a small momentum difference.
    f = world.Frame(0)
    return 1/f.speed**2


def critical():
    u = 4-2*sqrt(3)
    excess = 1/(u*world.Frame(u).speed*3*sqrt(3))-1
    if abs(excess)>2.e-15:
        raise ArithmeticError("critical curve")
    # Radial samples at arbitrary offset, 32 per Schwarzschild radius.
    _,hi = shadow.bracket(32)
    return 0.,float((shadow.I(hi).sqrt()-1).high)


def measured_band(row):
    return [row["metrics"]["observed_"+k] for k in ("low","high")]


def radio(case,row):
    day = binaries.DAY
    unit = binaries.eclipses.T_SUN
    def orbit(days,x,y,e=0):
        return world.Orbit(x*unit,y*unit,float(days)*day,e)
    def rate(days,x,q):
        return 1.e15*orbit(days,x,q*x).rate()
    if case=="j2222-structured-radiation":
        d = row["source_inputs"]
        def pick(label,j):
            x,w = map(float,d[label])
            return x+2*j*w
        def at(j):
            return orbit(pick("days",-j),pick("wd_mass_solar",j),pick("pulsar_mass_solar",j),
                         pick("eccentricity",j))
        centre,upper,lower = at(0),at(1),at(-1)
        p = centre.rate()*1.e15
        # The central Shapiro-only point itself is an admissible witness.
        forecast = [1.e15*v.rate() for v in (upper,lower)]
    else:
        if case=="j1738-directional-radiation":
            d = row["model_inputs"]
            days,x,q = d["orbital_period_days"],d["companion_mass_solar"],d["mass_ratio"]
            m,n = d["companion_two_error_interval"],d["ratio_two_error_interval"]
        elif case=="j0348-spectrum-decay":
            days,x = binaries.PDAYS,row["atmospheric_mass_solar"]
            q,w = row["measured_ratio"]
            m,n = row["mass_range"],(q-2*w,q+2*w)
        elif case in G["distant"]:
            days,x,q = .6046727138556,.165,10.44
            m,n = (.135,.195),(10.22,10.66)
        else:
            raise ValueError(case)
        p = rate(days,x,q)
        forecast = [rate(days,m[j],n[j]) for j in (1,0)]
    lo,hi = measured_band(row)
    ok = forecast[0]<=hi and forecast[1]>=lo
    if case=="j2222-structured-radiation" and ok and not lo<=p<=hi:
        raise ArithmeticError("require a central witness for the eccentric case")
    return [p]*len(row["comparison"]["points"]),ok,dict(forecast=forecast,band=[lo,hi])


def survey(case,row):
    record = archive("circular")
    controls = record["controls"]
    lo,hi = measured_band(row)
    if [lo,hi]!=record["survey"]:
        raise ArithmeticError("changed survey")
    if case==circular.r.CASE:
        v = controls["inherited"]["trials"][0]
        if not (v["survey"] and not v["old_survey"] and
                row["prior_prompt_witness"]==record["historical"]["prior_prompt_witness"]):
            raise ArithmeticError("Brown control")
        nominal = row["nominal"]
        x = circular.reduced([*nominal["masses"],*nominal["radii"],84.4],nominal["spin"],(.2,.2))
        if abs(x-row["comparison"]["points"][0]["standard"])>1.e-9:
            raise ArithmeticError("nominal and selected inputs must be separate")
        return [x],v["survey"],dict(conditional=True,band=[lo,hi],example=v["rate"],
                        example_reference=record["historical"]["prior_prompt_witness"]["reference"],
                        example_residual=v["residual"],nominal_inside=lo<=x<=hi,
                        state=controls["inherited"]["state"],central=controls["central"]["trials"][0]["rate"],
                        lost_broad_example=controls["broad_only"]["trials"][0])
    if case in G["structure"]:
        k = study.polytrope(1.5).response.inertia
        inertia = (k,k)
    elif case in G["overlap"]:
        inertia = tuple(map(float,circular.m.t.K))
    else:
        inertia = (.2,.2)
    samples = []
    for z in [row["nominal"],*row["witnesses"]]:
        state = [*z["masses"],*z["radii"],84.4]
        p = circular.reduced(state,z["spin"],inertia)
        if abs(p-z["reference"]*1.e12)>1.e-8:
            raise ArithmeticError("mass, spin or moment changed")
        samples.append(dict(input=state[:4],spin=z["spin"],rate=p,inside=lo<=p<=hi,
                            residual=p-record["observed"],previous=z["candidate"]*1.e12,
                            standard=z["reference"]*1.e12))
    return [samples[0]["rate"]],any(s["inside"] for s in samples),dict(band=[lo,hi],samples=samples,inertia=inertia)


def read(case,row):
    gain,beta,gamma = weak()
    detail = {}
    if case in G["spectra"]+G["distant"]:
        return radio(case,row)
    if case in G["survey"]+G["structure"]+G["overlap"]:
        return survey(case,row)
    if case not in {k for group in G.values() for k in group}:
        raise ValueError(case)
    pts = row["comparison"]["points"]
    def sigma(x,n):
        return [x]*len(pts), all(abs(x-v["observed"])<=n*v["observed_se"] for v in pts),detail
    if case=="capture-mass-energy":
        return sigma(mass_ratio(),2)
    if case=="raised-clock":
        return sigma(lift(),2)
    if case=="gravity-probe-a-clock":
        return sigma(1.e6*(gain-1),2)
    if case=="pound-snider-stationary-shift":
        v, = pts
        return [gain],abs(gain-v["observed"])<=row["systematic_limit"]+1.96*v["observed_se"],detail
    if case in G["redshift"]:
        g = row["calibration"]["signed_local_gravity_m_s2"]
        return sigma(-1.e19*world.Frame(0).shift_from(world.Frame(-g*.01/C**2)),1)
    if case in G["atoms"]+G["lines"]:
        # Every rest frequency and the local reference share the same tag.
        ratio = world.Frame(.5).energy(2,0)/world.Frame(.5).energy(1,0)/2
        if case=="solar-hydrogen-continuum-window":
            values = [z["reference_A"]/(float(continuum.LAB_RATIO)*ratio)
                      for z in continuum.solar()["quiet_sun"] for _ in range(2)]
            ok = all((x-v["observed"])*(-1)**j>=0 for j,(x,v) in enumerate(zip(values,pts,strict=True)))
            return values,ok,detail
        if case=="hydrogen-8d-seasonal-line":
            cov = rydberg.analysis()["contrast_covariance"]
            values = [(ratio-1)*v["khz_per_unit"] for v in rydberg.analysis()["contrasts"]]
            r = [[x-v["observed"]] for x,v in zip(values,pts,strict=True)]
            chi = sum(x[0]*z[0] for x,z in zip(r,rydberg.solve(cov,r),strict=True))
            return values,chi<=5.991,dict(chi2=chi,covariance=cov)
        if ratio!=1 or gain!=1:
            raise ArithmeticError("universal frequency conversion required")
        return sigma(ratio-1,1.96)
    if case in G["solar"]:
        z = (eclipse.limb_report if case==G["solar"][0] else eclipse.star_report)(F(gamma))
        return [v["hajduch"] for v in z["comparison"]["points"]],z["status"]=="PASS",z["metrics"]
    if case=="mercury-perihelion":
        return sigma(beta-1,2)
    if case=="mercury-range":
        values = list(simulator.mercury.forecast(F(beta),F(gamma)))
        if len(values)!=220 or any(d!=v["setting"] or x!=v["observed"]
                for (d,(x,_,_)),v in zip(values,pts,strict=True)):
            raise ValueError("range protocol")
        y = [z for _,(_,z,_) in values]
        a = simulator.rms([z-v["observed"] for z,v in zip(y,pts)])
        b = simulator.rms([v["observed"] for v in pts])
        return y,a<b,dict(rms=a,deadline=b)
    if case in G["shadow"]:
        value,high = critical()
        bounds = [v["displayed_equal_tail_95"] if "displayed_equal_tail_95" in v
                  else [v["credible68_low"],v["credible68_high"]] for v in pts]
        return [value]*len(pts),all(a<=value<=high<=b for a,b in bounds),dict(bands=bounds,maximum=high)
    if case in G["arrivals"]:
        r = circular.r
        rate = circular.reduced([.26,.50,r.EC.R1,r.EC.R2,84.4],0,(.2,.2))*1.e-12
        sd = r.EC.MASS_PDOT_SD if case==G["arrivals"][0] else 0
        y,j = [r.EC.evaluate(cal,rate,sd) for cal in (r.EIGHT,r.ELEVEN)]
        return y["predictions_s"],y["joint_square"]<=y["threshold"],dict(
            rate=rate,mass_error=sd,eight=y["joint_square"],eleven=j["joint_square"],threshold=j["threshold"])
    if case in G["pulsars"]:
        o = archive("crossing")["results"][case]
        if row["comparison"]!=o["reference"] or row["criterion"]!=o["criterion"]:
            raise ValueError("changed timing inputs")
        y = o["forward"]
        return [y["direct"]],y["outcome"]=="pass",y
    raise ValueError(case)


def laboratory():
    """Supplementary SR comparisons and the adverse digitized speed series."""
    f = world.Frame(0)
    ref = clocks.run("proper",0,0)
    p,a,r,s = 777210326.98,384225534.98,546455143.,546474960.7
    b = (p*s-a*r)/(p*s+a*r)
    prediction = (f.clock(b)/sqrt((1-b)*(1+b))-1)*1.e9
    li = clocks.reading(prediction,ref["lithium"]["observed"],ref["lithium"]["sigma"])
    beta = sqrt(1-1/29.33**2)
    ratio = sqrt((1-beta)*(1+beta))/f.clock(beta)
    mu = clocks.reading(2.19711*ratio,2.1966,hypot(.002,.00008*ratio))
    motion = []
    for z in ref["motion"]["points"]:
        def shift(v):
            return 1.e15*f.shift_from(f,beta=v/C)
        lo,hi = z["speed_range"]
        ok = (shift(hi)<=z["observed"]+2*z["sigma"] and shift(lo)>=z["observed"]-2*z["sigma"])
        if ok!=z["supported"]:
            raise ArithmeticError("changed graph decision")
        motion.append(dict(**clocks.reading(shift(z["rms"]),z["observed"],z["sigma"]),supported=ok))
    if not (li["pass"] and mu["pass"] and len(motion)==7 and not all(v["supported"] for v in motion)):
        raise ArithmeticError("lost SR controls")
    return dict(lithium=li,muon=mu,motion=motion,previous=ref)


def one(prep,case,reader=read):
    row = registered(prep,case)
    values,ok,details = reader(case,row)
    points = [dict(p,reduced=x,reduced_minus_observed=x-p["observed"])
              for x,p in zip(values,row["comparison"]["points"],strict=True)]
    aliases = {}
    for z in coverage.read("coverage.json")["entries"]:
        if z["coverage"]!="replacement" or z["implementation"]!=case:
            continue
        old = registered(prep,z["case"])
        same = shadow.comparable if case==shadow.CASES[1] else parity.same_measurement
        if not same(old,row) or old["status"]!="GAP":
            raise ValueError(f"unmatched protocol {z['case']}")
        aliases[z["case"]] = dict(points=old["comparison"]["points"],status=old["status"],
                                   digest=parity.fingerprint(old),criterion=old["criterion"])
        if case=="mercury-range":
            details["station_controls"] = old["station_controls"]
            if len(old["station_controls"])!=13:
                raise ValueError("station checks")
    components = details.get("components",[])
    if case in G["redshift"]+("hydrogen-6p-seasonal-lines","hydrogen-8s-8d-repetition"):
        cutoff = 1 if case in G["redshift"] else 1.96
        components = [p["setting"] for p in points if abs(p["reduced_minus_observed"])<=cutoff*p["observed_se"]]
    return dict(digest=parity.fingerprint(row),criterion=row["criterion"],source=row["source"],
                previous=row["status"],standard=row["standard"]["status"],unit=row["comparison"]["unit"],
                passed=bool(ok),aliases=aliases,components=components,conditional=details.get("conditional",False),
                points=points,details=details)


def partition(entries,rows):
    shared,remaining = [],[]
    for z in entries:
        name = z["implementation"] if z["scope"]=="case" else z["case"]
        current = rows.get(name)
        key = (z["case"],z["scope"],z["setting"])
        if current is None:
            ok = False
        elif z["scope"]=="component":
            ok = z["setting"] in current["components"]
        elif z["scope"]=="calibration":
            ok = current["conditional"] and current["passed"]
        else:
            ok = current["passed"] and (name==z["case"] or z["case"] in current["aliases"])
        (shared if ok else remaining).append(key)
    return dict(shared=shared,remaining=remaining,
                counts=dict(Counter(k[1] for k in shared)),
                direct=sum(z["coverage"]=="direct" and z["scope"]=="case" and
                           (z["case"],"case","") in shared for z in entries))


def run(part):
    if part=="tests":
        suite = unittest.defaultTestLoader.loadTestsFromName(__package__+".test_readings")
        tests = unittest.TextTestRunner().run(suite)
        if not tests.wasSuccessful():
            raise ArithmeticError("adapter tests")
        return tests.testsRun
    if part=="control":
        audit = coverage.audit()
        if audit["entries"]!=coverage.read("coverage.json")["entries"]:
            raise ArithmeticError("changed selection")
        return audit["by_scope"]
    if part=="laboratory":
        return laboratory()
    prep,group = part.split(".")
    return {case:one(prep,case) for case in G[group]}


def reduce_rows(data,ids):
    if set(data)!={(k,) for k in GRID["part"]}:
        raise ValueError("missing instrument replay")
    def get(label):
        return data[(label,)]["row"]
    entries = coverage.read("coverage.json")["entries"]
    views = {}
    for prep in PREPS:
        rows = {k:v for group in G for k,v in get(prep+"."+group).items()}
        if len(rows)!=sum(map(len,G.values())):
            raise ValueError("overlapping groups")
        views[prep] = rows
    if views[PREPS[0]]!=views[PREPS[1]]:
        raise ValueError("preparation difference")
    rows = views[PREPS[0]]
    review = partition(entries,rows)
    regressions = [k for k,v in rows.items() if not v["passed"] and v["standard"]=="PASS"]
    tests = archive("regression")["tests"]
    if (tests["failures"] or tests["errors"] or tests["unexpected_successes"] or
        len(entries)!=82 or len(review["remaining"])+len(review["shared"])!=len(entries)):
        raise ArithmeticError("baseline changed")
    return dict(inputs=ids,sources=SOURCES,preparations=PREPS,baseline=get("control"),
                tests=get("tests"),regressions=regressions,review=review,
                laboratory=get("laboratory"),readings=rows)


if __name__=="__main__":
    if len(sys.argv)>1:
        part = sys.argv[1]
        evidence("reading",dict(parameters=dict(part=part),sources=SOURCES,row=run(part)))
        verdict("diagnostic")
    else:
        results = reduce_rows(*collect("world-readings-run",GRID,lambda z:z["sources"]==SOURCES))
        evidence("summary",results)
        verdict("gap" if results["regressions"] else "diagnostic")
