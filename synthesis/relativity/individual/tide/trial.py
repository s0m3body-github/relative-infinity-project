"""Schedule the finite tidal contacts on the original Brown and broader boxes."""
from collections import Counter
import io
import json
from pathlib import Path
import sys
import unittest

from rip_queue.data import sha
from rip_queue.science import evidence, verdict
from rip_queue.parallel_reductions import parents

from .. import brown as r
from . import source, sensor as d

HERE = Path(__file__).parent
FILES = ("protocol.md","test_source.py","test_sensor.py","source.py","sensor.py","trial.py",
         "repair.md","test_optics.py")
SOURCES = dict(original=r.SOURCES, files={path.name:sha(path) for path in
               [*(HERE/k for k in FILES),Path(source.exchange.__file__),
                Path(source.material.__file__),Path(source.orbits.__file__)]})
GRID = dict(part=["tests", *r.PREPS, "optics",
                  *(f"{v}-{b}-{n}" for n in d.SAMPLES for b in d.BITS for v in d.RADII)])


def checks():
    names = [__package__+".test_"+k for k in ("source","sensor")]
    names += ["synthesis.relativity.individual.test_"+k for k in ("brown","brown_merge","shadow")]
    names += ["simulator.test_"+k for k in ("directional_stress","eclipse_shape","stellar_overlap",
              "binary_structure","binary_impedance","binary_delay","j0651_quadrature",
              "j0651_secondary","j0651_scale","parity","ion_current")]
    out = io.StringIO()
    result = unittest.TextTestRunner(stream=out).run(unittest.defaultTestLoader.loadTestsFromNames(names))
    if not result.wasSuccessful() or result.skipped:
        raise ArithmeticError(out.getvalue()[-3200:])
    return dict(names=names,tests=result.testsRun)


def signed(rate, measured):
    low,high = r.band()
    return dict(rate=rate,residual=rate-measured,survey=low<=rate<=high,arrivals=r.clocks(rate))


def anchor(prep):
    raw = r.original(prep)
    rows = {}
    for key in ("inherited","central","upper"):
        control = raw["fixed"][key]["common"][0]
        state = control["state"]
        m = source.circular(r.P,state[:2],state[2:4],0)
        if abs(m["fixed"]-control["rate"])>1.e-10 or abs(m["tidal"]-control["reference"])>1.e-10:
            raise ArithmeticError("different source or response")
        z = d.evaluation(state)
        rates = dict(reference=control["reference"],fixed=m["fixed"],tidal=m["tidal"],
                     reversed=m["reversed"],hot_primary=raw["fixed"][key]["577"][0]["rate"],
                     slow_edge=z["zero"][1],fast_edge=z["zero"][0])
        rows[key] = dict(bounds=z,contacts=m,
                         signed={k:signed(v,raw["observed"]) for k,v in rates.items()})
    return dict(rows=rows,original=raw)


def optical():
    suite = unittest.defaultTestLoader.loadTestsFromName(__package__+".test_optics")
    if not unittest.TextTestRunner().run(suite).wasSuccessful():
        raise ArithmeticError("high mass regression")
    out = {}
    for key,v in r.geometry()["fits"].items():
        state = v["at_zero"]["state"]
        z = d.evaluation(state)
        m = source.circular(r.P,state[:2],state[2:4],1)
        if abs(v["at_sync"]["reference"]-m["tidal"])>1.e-10:
            raise ArithmeticError("reference mismatch")
        t = d.orbital(state,1)["reference"]*r.I(r.F(z["dyadic96"]["floor"],r.I.unit),1)
        out[key] = dict(bounds=z,synchronous=d.ends(t),fixed=m["fixed"],
                       gr=v["at_sync"]["reference"],older_hot=v["at_sync"]["rate"],
                       inside=r.band()[0]<=t.low<=t.high<=r.band()[1])
    return out


def evaluate(part):
    if part in r.PREPS:
        return anchor(part)
    if part=="tests":
        return checks()
    if part=="optics":
        return optical()
    return d.sample(*map(int,part.split("-")))


def reduce():
    packets,ids = parents("individual-tide-run",lambda p:p["part"]=="optics")
    previous = {k:v for k,v in SOURCES["files"].items() if k not in ("repair.md","test_optics.py")}
    previous.update({"sensor.py":"a0ec92178403fc480cb2af2017e3a974d9d6a5d25e85fe29aa9b9bcdf505dc90",
                     "trial.py":"bbda84bec413617489edd1fe40e2cb29650e36b7655640edc2c61f05c8570140"})
    rows = {}
    for par,files in packets:
        rec = files["reading.json"]
        allowed = [SOURCES] if par["part"]=="optics" else [SOURCES,{**SOURCES,"files":previous}]
        if par!=rec["parameters"] or rec["sources"] not in allowed or par["part"] in rows:
            raise ValueError("inconsistent evidence")
        rows[par["part"]] = rec["row"]
    if set(rows)!=set(GRID["part"]):
        raise ValueError("missing trial")
    a,b = [rows[k] for k in r.PREPS]
    rounding = r.compare_preparations(a["original"],b["original"])
    for key,entry in a["rows"].items():
        other = b["rows"][key]
        if entry["bounds"]!=other["bounds"]:
            raise ArithmeticError("dyadic bounds differ")
        for law,v in entry["signed"].items():
            w = other["signed"][law]
            if abs(v["rate"]-w["rate"])>1.e-11 or v["survey"]!=w["survey"]:
                raise ArithmeticError("preparation mismatch")
    samples,summary = {},{}
    for v in d.RADII:
        for bits in d.BITS:
            trials = [rows[f"{v}-{bits}-{n}"] for n in d.SAMPLES]
            fine = trials[-1]
            summary[f"{v}-{bits}"] = group = dict(status=fine["status"],floor=fine["power_floor"],
                                                    valid=fine["valid"],n=fine["n"])
            if all(x["status"]!="unresolved" for x in trials):
                group["mean"] = [fine[k]["average"] for k in ("near","far")]
                group["change"] = max(abs(fine[k]["average"]-trials[-2][k]["average"])
                                      for k in ("near","far"))
            samples[f"{v}-{bits}"] = trials
    old = a["original"]
    test = a["rows"]["inherited"]
    z = test["bounds"]
    alternate = d.evaluation(z["state"])
    for key in ("zero","every"):
        if not r.I.raw(*z["dyadic96"][key]).overlaps(r.I.raw(*alternate["dyadic96"][key])):
            raise ArithmeticError("different orbital predictions")
    ok = (z["optical"] and z["zero_pass"] and z["eight"] and not z["eleven_possible"]
          and not test["signed"]["fixed"]["survey"] and test["signed"]["reference"]["survey"]
          and summary["2-20"]["status"]=="bounded" and summary["2-20"]["floor"]==z["power_floor"])
    return dict(inputs=ids,sources=SOURCES,prior_files=previous,tests=rows["tests"],
                preparations=r.PREPS,alternative=alternate,
                rounding=rounding,original={k:x for k,x in old.items() if k!="fixed"},
                inputs_by_calibration=a["rows"],photometry=rows["optics"],grid=summary,
                sweeps=samples,resolution_counts=dict(Counter(y["status"] for y in summary.values())),
                inherited_recovered=ok)


if __name__=="__main__":
    if len(sys.argv)>1:
        part = sys.argv[1]
        evidence("reading",dict(parameters=dict(part=part),sources=SOURCES,row=evaluate(part)))
        verdict("pass" if part=="tests" else "diagnostic")
    else:
        z = reduce()
        evidence("summary",z)
        verdict("pass" if z["inherited_recovered"] else "gap")
