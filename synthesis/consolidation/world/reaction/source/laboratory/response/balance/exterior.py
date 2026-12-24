"""A common-strength interval from two independently driven, distant experiments."""
from pathlib import Path
from math import hypot
import json
import sys
import unittest

from gravity.rotating_source import survey,model
from rip_queue.data import sha
from rip_queue.science import evidence,verdict
from synthesis.consolidation.shear.summarize import collect
from ... import rotor,pendulum,trial,closer
from .. import mixture as m

HERE = Path(__file__).parent
FILES = ("exterior.md","exterior.py","test_exterior.py","../mixture_results.json",
         "../two_results.json","../../phase_results.json","../../isolated_results.json")
SOURCES = m.SOURCES|{k:sha(HERE/k) for k in FILES}
OLD = json.loads((HERE/"../../isolated_results.json").read_text())
SURVEY = json.loads((HERE/"../../phase_results.json").read_text())["surveys"]
ATOM = json.loads((HERE/"../mixture_results.json").read_text())["results"]
SIMPLE = json.loads((HERE/"../two_results.json").read_text())["results"]
UNIT = pendulum.g.G/float(model.nominal().G)
CHECKS = ("tests","original","clock","timing","phase","tungsten","local")
GRID = dict(part=[*CHECKS,"maryland",*SURVEY])


def clearance():
    geom = pendulum.g.GEOMETRY
    d = float(geom["pivot_position_errors_m"])
    r = hypot(float(pendulum.g.PIVOT_X)-d,float(pendulum.g.PIVOT_Z)-d)
    r -= float(pendulum.g.ARM)+float(geom["arm_error_m"])+.324
    r -= (float(pendulum.g.BASELINE)+float(geom["baseline_error_m"]))/2+hypot(.051,.0445)
    low,high = survey.survey_limits()
    return r,float(low.rho-model.support_radius(high.triple_radius,high))


def window(phase,obs,half):
    return sorted(((obs-half)/phase,(obs+half)/phase))


def optical(r,ratio):
    lo,hi = 0.,float("inf")
    for s in (-1,1):
        for t in (-1,1):
            slope = s*r["optical"]+2*t*r["optical_se_max"]
            bound = 2*r["se"]+s*r["observed"]
            if slope>0:
                lo = max(lo,(1-bound/slope)/ratio)
            elif slope<0:
                hi = min(hi,(1-bound/slope)/ratio)
            else:
                assert bound>=0
    return [lo,hi]


def intersection(bands):
    lower = max(bands,key=lambda k:bands[k][0])
    upper = min(bands,key=lambda k:bands[k][1])
    return dict(range=[bands[lower][0],bands[upper][1]],active=[lower,upper])


def hanford(v):
    peaks = {h:z*UNIT for h,z in v.items()}
    old = rotor.readings(peaks)
    direct,swapped = {},{}
    for k,z in old.items():
        if k.endswith("Hz"):
            direct[k] = window(z["prediction"],z["observed"],2*z["sd"])
    for r in rotor.records.calibration_rows():
        h = r["harmonic"]
        k = f"pair {r['pair']} {h}f"
        swapped[k] = optical(r,peaks[str(h)]/rotor.records.PUBLISHED[h][0])
    bands = direct|swapped
    for k,(lo,hi) in bands.items():
        assert old[k]["passed"]==(lo<=1<=hi)
    return dict(readings=old,limits=bands,force=intersection(direct),optical=intersection(swapped),
                both=intersection(bands),lost_original=[k for k,z in old.items() if not z["passed"]])


def maryland():
    q = OLD["lead"]["full"]
    vals = {k:v["prediction"] for k,v in OLD["lead"].items()}
    vals.update(reference=q["reference"],authors=q["authors"],
                refined=q["prediction"]+OLD["changes"]["2-refine"]["lead"],
                independent=1000*pendulum.g.prediction(4096)["full_E"])
    values = {}
    for k,p in vals.items():
        bound = window(p,q["observed"],q["two_sigma"])
        values[k] = dict(prediction=p,residual=p-q["observed"],range=bound)
    return dict(measurement=q,clearance=clearance()[0],values=values)


def run(k):
    if k=="original":
        return trial.original()
    if k in ("timing","clock"):
        return closer.checks(k)
    if k=="phase":
        return m.transfer.d.run(k)
    if k=="tungsten":
        return m.transfer.run("original")
    if k in ("tests","local"):
        names = [__package__+".test_exterior"] if k=="tests" else [
            "synthesis.consolidation.world.reaction.source.laboratory.test_"+q
            for q in ("field","boundary","phase")]
        z = unittest.TextTestRunner().run(unittest.defaultTestLoader.loadTestsFromNames(names))
        return dict(ok=z.wasSuccessful(),tests=z.testsRun)
    if k=="maryland":
        return maryland()
    record = SURVEY[k]
    local = hanford(record["local"])
    ends = [hanford({h:v[j] for h,v in record["bands"].items()}) for j in (0,1)]
    return dict(local=local,ends=[{n:v[n] for n in ("force","optical","both")} for v in ends],
                prior_misses=record["miss"])


def compare():
    data,digests = collect("world-exterior-run",GRID,lambda q:q["sources"]==SOURCES)
    items = {k:v["row"] for (k,),v in data.items()}
    checks = {k:items.pop(k) for k in CHECKS}
    flags = [k for k,q in checks.items() if not q["ok"]]
    lead = items.pop("maryland")
    low = min(r["cases"]["published/primary"]["necessary"] for r in ATOM.values())
    simple = min(r["contrasts"]["eleven_sixteenths"]["necessary"] for r in SIMPLE.values())
    fitted = ATOM["second"]["cases"]["published/primary"]["strength"]
    for row in lead["values"].values():
        pred = row["prediction"]*fitted
        row.update(at_fitted=pred,excess=abs(pred-lead["measurement"]["observed"])-lead["measurement"]["two_sigma"],
                   gap=low-row["range"][1],rounded_gap=simple-row["range"][1])
    base = items["geometry-nominal-mid"]["local"]
    extremes = {}
    for name in ("force","optical","both"):
        key = max(items,key=lambda k:items[k]["local"][name]["range"][1])
        extremes[name] = dict(setting=key,high=items[key]["local"][name]["range"][1])
    if (base["lost_original"] or abs(lead["values"]["independent"]["prediction"]-
                                    lead["values"]["reference"]["prediction"])>1.e-6):
        flags.append("replay")
    return dict(inputs=digests,sources=SOURCES,flags=flags,tests=checks,
                necessary=low,rounded=simple,fitted=fitted,maryland=lead,
                hanford=dict(clearance=clearance()[1],nominal=base,largest=extremes,surveys=items))


if __name__=="__main__":
    if len(sys.argv)>1:
        k = sys.argv[1]
        z = run(k)
        evidence("reading",dict(parameters=dict(part=k),sources=SOURCES,row=z))
        verdict("gap" if not z.get("ok",True) else "diagnostic")
    else:
        z = compare()
        evidence("summary",z)
        verdict("gap" if z["flags"] else "diagnostic")
