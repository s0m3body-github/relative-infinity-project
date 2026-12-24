"""Re-use each trial's sealed photometry once. No timing-selected optical solution."""
from collections import Counter, defaultdict
from fractions import Fraction as F
import json
from pathlib import Path
import unittest

from rip_queue.data import sha
from rip_queue.parallel_reductions import parents
from rip_queue.science import evidence, verdict
from ..spin.inertia.diagnostics import matched as m
from . import sensor as d
from .sensor import I, r

HERE = Path(__file__).parent
MATCHED = m.HERE/"matched.json"
FILES = [MATCHED, m.HERE/"inject.json", *(HERE/f for f in
        ("optical.py","optical.md","test_optical.py","sensor.py","result.json"))]
BOUNDS = dict(survey=tuple(-F(v) for v in reversed(r.band())), eclipses2=m.h.band("eclipses",2))


def total_weight(k):
    w = r.c.orbits.load(k)[2]
    total = sum(map(F,w))
    if min(w)<0 or abs(total-1)>F(1,10**10):
        raise ArithmeticError("invalid mode weights")
    return total


def quartic(h,bits):
    t = h*h
    q = I(F(1,2**bits) if bits else 0)
    x = 4*t*t/(1-t) + 2*q/t
    y = 16*t*t/(1-2*t) + q/t
    u = (5*t/8+(x*x+y*y).sqrt())/(3+15*t/8)
    return u*u


def status(interval,lo,hi):
    if lo<=interval.low<=interval.high<=hi:
        return "pass"
    if interval.high<lo or interval.low>hi:
        return "miss"
    return "edge"


def limit(z,spin,weights):
    gr = I.raw(*z["rates"]["prompt"]["interval96"])
    state = z["state"]
    x,y = [I(F(t)) for t in state[:2]]
    w = (y*weights[0]+x*weights[1])/(x+y)
    h = d.spacing(state,2)
    def bound(err):
        if err.high>=1:
            raise ArithmeticError("a bearing can vanish")
        lo = (3+w*(1-2*err))/4
        hi = (3+w)/4
        return gr*I((lo*lo).low,(hi*hi).high)
    broad = bound(d.error2(h,20))
    fine = bound(quartic(h,20))
    if not broad.a<=fine.a<=fine.b<=broad.b:
        raise ArithmeticError("nested error bounds")
    f = F(spin,100)
    heat = m.t.heat((x,y),fine,[f*(1-f)]*2)
    return broad,fine,{k:min(v)>=0 for k,v in heat.items()}


def evaluate():
    archive = json.loads(MATCHED.read_bytes())
    packets,ids = parents("j0651-matched-trials")
    if ids!=archive["inputs"] or len(ids)!=400 or archive["sources"]!=m.SOURCE:
        raise ValueError("the complete matched study is required")
    weights = tuple(map(total_weight,m.t.SPECTRA))
    totals = defaultdict(Counter)
    details,flags = {},[]
    for params,files in packets:
        sealed,reading = files["optical.json"],files["reading.json"]
        if sealed["parameters"]!=params or reading["parameters"]!=params or reading["sources"]!=m.SOURCE:
            raise ValueError("mismatched parent")
        row = sealed["row"]
        name,p = row["name"],row["spin"]
        stage = "full" if row["fold"]=="all" else "fold"
        _,pix,model = name.split("/")
        for tag,item in row["results"].items():
            key = f'{name}/{p}/{tag}'
            counter = [totals[stage],totals[f"{stage}/{pix}/{model}/{p}/{tag}"]]
            def mark(label,n=1):
                for t in counter:
                    t[label]+=n
            trials = item["trials"]
            pick = min((j for j,z in enumerate(trials) if z["success"]),
                       key=lambda j:trials[j]["cost"],default=None)
            if pick!=item["pick"]:
                raise ValueError("training choice")
            mark("total")
            mark("failed_attempts",sum(not t["success"] for t in trials))
            if pick is None:
                mark("incomplete")
                continue
            best = trials[pick]
            if best!=reading["row"]["results"][tag]["trials"][0]:
                raise ValueError("sealed optical winner changed")
            z = reading["clock"][tag]
            if stage=="full" and archive["full"][key]["state"]!=z["state"]:
                raise ArithmeticError("archive state")
            broad,fine,heat = limit(z,p,weights)
            mark("eligible")
            if not item["old_ok"]:
                mark("restored")
            if best.get("edge"):
                mark("boundary")
            spread = z["near_optima"][1]-z["near_optima"][0]
            if spread>.046:
                mark("spread_over_two_errors")
            if z["at95"] and z["at95"]["rates"]["transport"]["passes"]["eclipses2"]:
                mark("at95")
            for k,ok in heat.items():
                if ok:
                    mark("heat_"+k)
            for law,y in z["rates"].items():
                if y["eleven"]<=r.EC.THRESHOLD[11]:
                    raise ArithmeticError("lost adverse eclipse control")
                if y["eight"]<=r.EC.THRESHOLD[8]:
                    mark(law+"_eight")
            for band,(lo,hi) in BOUNDS.items():
                ref = z["rates"]["prompt"]["passes"][band]
                for law,y in z["rates"].items():
                    if y["passes"][band]:
                        mark(band+"_"+law)
                result = status(fine,lo,hi)
                mark(band+"_"+result)
                if ref:
                    mark(band+"_covered" if result=="pass" else band+"_open")
                    if status(broad,lo,hi)!="pass":
                        mark(band+"_coarse_open")
                    if result!="pass" or not z["rates"]["transport"]["passes"][band]:
                        flags.append(dict(key=key,fold=row["fold"],band=band,status=result,
                                          rates={k:v["signed"] for k,v in z["rates"].items()},
                                          tidal=d.ends(-fine)))
            if stage=="full":
                details[key] = dict(tidal=d.ends(-fine),previous_bound=d.ends(-broad),heat=heat,
                                  survey_residual=d.ends(-fine-I(F(SURVEY))),
                                  eclipse_residual=d.ends(-fine+m.h.CLOCKS["eclipses"][0]),
                                  square_eight=[r.clocks(v)["eight"]["joint_square"] for v in d.ends(-fine)])
    if (totals["full"]["total"],totals["fold"]["total"])!=(320,1280):
        raise ValueError("unexpected optical grid")
    held = Counter()
    for name,group in archive["groups"].items():
        for spin,trial in group.items():
            label = str(trial.get("direction","incomplete"))
            held[spin+"/"+label]+=1
    return dict(files={p.name:sha(p) for p in FILES},inputs=ids,weights=list(map(str,weights)),
                counts=dict(totals),held=dict(held),full=details,flags=flags)


SURVEY = json.loads((HERE/"result.json").read_bytes())["original"]["observed"]


if __name__=="__main__":
    suite = unittest.defaultTestLoader.loadTestsFromNames(
        [__package__+".test_"+k for k in ("source","sensor","optics","optical")])
    result = unittest.TextTestRunner().run(suite)
    if not result.wasSuccessful():
        raise ValueError("directional regressions")
    evidence("summary",dict(tests=result.testsRun,**evaluate()))
    verdict("diagnostic")
