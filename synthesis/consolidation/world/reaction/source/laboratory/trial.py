"""One static inverse of the finite wave operator for two independently surveyed experiments."""
from itertools import product
from pathlib import Path
import sys
import unittest

from rip_queue.data import sha
from rip_queue.science import evidence, verdict
from synthesis.consolidation.shear.summarize import collect
from . import field,pendulum,rotor

HERE = Path(__file__).parent
FILES = ("protocol.md","field.py","test_field.py","pendulum.py","rotor.py","trial.py",
         "../links.py","../directions.py")
EXTERNAL = ("gravity/rotating_source/model.py","gravity/rotating_source/records.py",
            "foundations/finite_math/two_body_echo/gradiometer.py",
            "foundations/finite_math/two_body_echo/data/lead_pendulum.json",
            "gravity/tungsten_phase/apparatus.py",
            *(f"gravity/rotating_source/data/{s}.csv" for s in
              ("arm_ratios","arm_differences","forces","survey")))
SOURCES = {k:sha(HERE/k) for k in FILES}|{k:sha(Path(k)) for k in EXTERNAL}
PITCH = {"wheel":(.05,.025,.0125),"swing":(.2,.1,.05)}
BOX = (160,224,288)
CONTROLS = ("hanford-rotor-2f","hanford-rotor-3f","hanford-gravity-light","saturn-linear-tide",
            "lead-pendulum-gradient-sum","gold-sphere-force-shape","gold-sphere-gravity-transfer")
GRID = dict(part=["tests","reference","original",
                  *(f"{name}-{p}-{n}-{order}-{frame}-{kind}" for name,p,n,order,frame,kind in
                  product(PITCH,range(3),BOX,(1,3,5),("base","turn","shift"),("common","axis","prior"))
                  if kind=="common" or (order==5 and frame=="base")),
                  *(f"{name}-{p}-288-5-base-{control}" for name,p,control in
                    product(PITCH,range(3),("refine","controls")))])


def checks():
    z = unittest.TextTestRunner().run(unittest.defaultTestLoader.loadTestsFromName(__package__+".test_field"))
    return dict(ok=z.wasSuccessful(),tests=z.testsRun,mass=pendulum.balance(),
                residuals={k:field.verify(k) for k in ("common","prior","axis")})


def original():
    names = ("simulator.test_rotating_source","simulator.test_finite_source_echo")
    z = unittest.TextTestRunner().run(unittest.defaultTestLoader.loadTestsFromNames(names))
    from simulator.evidence import evaluate
    out = {}
    for case in CONTROLS:
        q, = evaluate("ideal",case)
        out[case] = dict(candidate=q["status"],standard=q["standard"]["status"],
                         criterion=q["criterion"],readings=q["comparison"]["points"])
    return dict(ok=z.wasSuccessful(),tests=z.testsRun,measurements=out)


def reference():
    from gravity.rotating_source.volume_check import direct
    from gravity.rotating_source.model import certify
    from gravity.rotating_source.records import TRANSFER_TOL,compact
    from gravity.rotating_source.survey import survey_errors
    out = {}
    for h in (2,3):
        q = certify(h)
        z = direct(h,6)
        out[str(h)] = dict(direct=float(abs(z)),cosine=float(z.real),sine=float(-z.imag),
                           certificate=list(map(float,q.full)),old_shape=compact(h,TRANSFER_TOL),
                           survey={str(k):float(v) for k,v in survey_errors(h).items()})
    return dict(wheel=out,lead=pendulum.reading(0.),old=pendulum.g.prediction())


def run(part):
    if part in ("tests","reference","original"):
        return dict(tests=checks,reference=reference,original=original)[part]()
    name,p,n,order,frame,kind = part.split("-")
    pitch = PITCH[name][int(p)]
    op = "common" if kind in ("refine","controls") else kind
    f = field.kernel(int(n),op)
    args = (f,pitch,int(order),frame)
    if name=="wheel":
        if kind=="controls":
            return {shape:rotor.measure(*args,shape=shape) for shape in
                    ("smallslug","smallmirror","centres")}
        if kind=="refine":
            return rotor.measure(*args,n=9,phases=144,torque=True)
        return rotor.measure(*args,torque=int(order)==5 and int(n)==288)
    if kind=="controls":
        return {s:pendulum.measure(*args,profile=s) for s in ("printed","radius","centre")}|{
               s:pendulum.measure(*args,shape=s) for s in ("half","ball","housing")}
    if kind=="refine":
        return pendulum.measure(*args,n=8,phases=192)
    return pendulum.measure(*args)


def peaks(z):
    return {h:v["peak"] for h,v in z.items()}


def score():
    data,ids = collect("world-laboratory-run",GRID,lambda z:z["sources"]==SOURCES)
    rows = {k:v["row"] for (k,),v in data.items()}
    tests,original,ref = [rows.pop(k) for k in ("tests","original","reference")]
    flags = [] if tests["ok"] and original["ok"] else ["tests"]
    reports = {}
    for key,v in rows.items():
        name,p,n,order,frame,kind = key.split("-")
        if kind=="controls":
            continue
        if name=="wheel":
            read = rotor.readings(peaks(v))
            failed = [k for k,q in read.items() if not q["passed"]]
            reports[key] = dict(two=v["2"]["peak"],three=v["3"]["peak"],failed=failed,
                                peak_change={h:v[h]["peak"]-ref["wheel"][h]["direct"] for h in v})
        else:
            report = pendulum.reading(v)
            reports[key] = dict(report,failed=[] if report["passed"] else ["trace"])
        if key.endswith("2-288-5-base-common") and reports[key]["failed"]:
            flags.append(key)
    a = "wheel-2-288-5-base-"
    b = "swing-2-288-5-base-"
    wheels = {"full":rotor.readings(peaks(rows[a+"common"])),
              "published":rotor.readings({str(h):v[0] for h,v in rotor.records.PUBLISHED.items()}),
              "lump":rotor.readings({"2":0.,"3":0.}),
              "no_third":rotor.readings({"2":rows[a+"common"]["2"]["peak"],"3":0.})}
    wheels.update({shape:rotor.readings(peaks(v)) for shape,v in rows[a+"controls"].items()})
    lead = {shape:pendulum.reading(v) for shape,v in rows[b+"controls"].items()}
    lead["full"] = pendulum.reading(rows[b+"common"])
    lead["zero"] = pendulum.reading(0.)
    trend = {}
    for name,p in product(PITCH,range(3)):
        def vector(n,k="common"):
            u = rows[f"{name}-{p}-{n}-5-base-{k}"]
            return peaks(u) if name=="wheel" else dict(trace=u)
        small,medium,large = [vector(n) for n in BOX]
        finer = vector(288,"refine")
        trend[f"{name}-{p}"] = {k:dict(boxes=[small[k],medium[k],large[k]],
                                      extrapolated=large[k]+(large[k]-medium[k])/((288/224)**5-1),
                                      quadrature_change=finer[k]-large[k]) for k in large}
    return dict(inputs=ids,sources=SOURCES,grid=rows,reports=reports,tests=tests,flags=flags,
                original=original,reference=ref,trend=trend,wheel=wheels,lead=lead,
                summary={k:dict(force=sum(int(z["passed"]) for j,z in v.items() if "Hz" in j),
                                pairs=sum(int(z["passed"]) for j,z in v.items() if "pair" in j))
                         for k,v in wheels.items()})


if __name__=="__main__":
    if len(sys.argv)>1:
        part = sys.argv[1]
        z = run(part)
        evidence("reading",dict(parameters=dict(part=part),sources=SOURCES,row=z))
        verdict("gap" if part in ("tests","original") and not z["ok"] else "diagnostic")
    else:
        z = score()
        evidence("summary",z)
        verdict("gap" if z["flags"] else "diagnostic")
