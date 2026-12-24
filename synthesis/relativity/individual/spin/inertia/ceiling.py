"""Independent of the optical optimizer, test the two objectives with missing fits."""

from fractions import Fraction as F
import io
import json
from math import nextafter
import unittest

from rip_queue.parallel_reductions import parents
from rip_queue.data import sha
from rip_queue.science import evidence, verdict
from . import survey as a
from .limit import I, U, c, r, s

RECEIPT = {"71af8300ca0747be9ef49c3090b3ad88":
           "7d3b83479a2d199ca554f10a2197208c49819a914595f50ef5978bc8a3707bce"}
FILES = ("ceiling.py","ceiling.md","test_ceiling.py","fits.json","limit.json","replay.json")
X,Y = [s.cells(i,1)[0] for i in (0,1)]


def prompt_maximum():
    x,y = I.raw(X.b,X.b), I.raw(Y.b,Y.b)
    return c.A0*x*y/s.cbrt(x+y)


def upper_corner():
    # Evaluate an interior witness within one binary64 step of each decimal edge.
    record = a.readout([nextafter(.277,0),nextafter(.53,0),r.EC.R1,r.EC.R2,84.4],"all")
    # Check the velocity at the exact decimal corner separately.
    x,y = I(F(".277")),I(F(".53"))
    velocity = c.SPEED*s.cbrt(x+y)*(y/(x+y))*r.cos_bound(F("5.6")*r.PI/180)
    if not F("606.9") < velocity.low < velocity.high < F("626.9"):
        raise ValueError("mass corner cannot pass the two nested velocity cuts")
    return record


def worst(power,beta,missing):
    value = power.sqrt()-2*beta*missing
    upper = I.raw(0,max(value.b,0))
    return upper*upper


def rates(bound):
    g = prompt_maximum()
    target = I(F(a.p.C))
    result = {}
    for key,ratio in bound["ratios"].items():
        cap = g * I.raw(ratio,ratio)
        result[key] = dict(upper96=cap.b, upper=float(cap.high),
                           signed_lower=float((target-cap).low),
                           fractional_lower=float(((target-cap)/target).low))
    printed = 4*r.PI*sum(F(q)**2 for q in a.OVERLAP)/(15*F("0.18"))
    beta = (1-s.ratio(X,Y))/4
    power = I.raw(bound["max_power"],bound["max_power"])
    co = g*worst(power,beta,1-printed)
    return dict(prompt_max=float(g.high), delayed=result,
                companion=dict(written=float(printed.high),beta_min=float(beta.low),
                               adverse_upper96=co.b,adverse_upper=float(co.high),
                               below_band=float((I(F(a.p.L))-co).low)))


def optical(data):
    if (len(data["groups"]),data["retained"],data["recovered"]) != (20,110,90):
        raise ValueError("missing optical inputs")
    results = {}
    for goal in a.GRID["goal"]:
        values,failed,empty = [],[],[]
        for key,row in data["groups"].items():
            options = row["fits"][goal]
            for start,sample in options.items():
                tag = "/".join([key,goal,start])
                if tag in data["failed"]:
                    failed.append(tag)
                if sample is None:
                    empty.append(tag)
                    continue
                if not sample["optical"] or not sample["gates"][goal]:
                    raise ArithmeticError("uncertified fit")
                for name,(rate,eight,eleven) in sample["rates"].items():
                    if eleven <= r.EC.THRESHOLD[11]:
                        raise ArithmeticError("journal control")
                    if goal in ("all","materials") or (goal=="shared" and name.startswith("chosen/")):
                        if not -a.p.H <= rate <= -a.p.L or eight > r.EC.THRESHOLD[8]:
                            raise ArithmeticError("endpoint failure")
                    if goal in ("prompt","delayed") and name=="chosen/"+goal:
                        if abs(rate+a.p.C) > 1e-10:
                            raise ArithmeticError("central witness")
            if row["best"][goal] is not None:
                values.append(row["best"][goal][0])
        results[goal] = dict(settings=len(values),empty=len(empty),nonconverged=len(failed),
                             span=[min(values),max(values)] if values else None)
    if sum(z["empty"] for z in results.values()) != len(data["missing"]):
        raise ArithmeticError("incomplete search log")
    return results


def main():
    packets,ids = parents("j0651-inertia-score")
    data = packets[0][1]["summary.json"]
    if ids != RECEIPT or data != json.loads((a.HERE/"limit.json").read_bytes()):
        raise ArithmeticError("parent hash or extracted data")
    log = io.StringIO()
    suite = unittest.defaultTestLoader.loadTestsFromName(__package__+".test_ceiling")
    run = unittest.TextTestRunner(stream=log).run(suite)
    if not run.wasSuccessful():
        raise ValueError(log.getvalue())
    levels = {n:{k:rates(v["bounds96"]) for k,v in level.items()}
              for n,level in data["levels"].items()}
    return dict(inputs=ids, sources={k:sha(a.HERE/k) for k in FILES},
                observed=-a.p.C, band=r.band(), unit=U, levels=levels,
                tests=run.testsRun, upper_corner=upper_corner(),
                optical=optical(json.loads((a.HERE/"fits.json").read_bytes())))


if __name__ == "__main__":
    evidence("summary",main())
    verdict("diagnostic")
