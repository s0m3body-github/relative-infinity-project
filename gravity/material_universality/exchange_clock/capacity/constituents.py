"""Cross the recorded Earth contrasts when rest energy is partitioned below the atom."""
from itertools import product
import sys
import unittest

import numpy as np
from scipy.optimize import brentq
from rip_queue.science import evidence, verdict
from gravity.material_universality import records
from gravity.material_universality.charged_binding.constants import PROTON_U, ELECTRON_U
from . import boost as b

P,E = float(PROTON_U),float(ELECTRON_U)
BINDING = {"metric":0., "electron":E, "unit":1., "neutron":b.NEUTRON}
LAWS = {"phase":0,"inertia":1,"compensated":-1}
CHARGED = ("split","joined")
PROFILES = ("single-1",)+tuple(f"{p}-{n}" for p,n in product(b.PROFILES[:3],b.STAGES))
OBS = records.observations()
DESIGN = records.composition()
DESIGN["Be-Ti-alt"] = (.99865-1.00107,DESIGN["Be-Ti"][1])
CAP = .004


def charges(h,k,role,charged,law):
    def anomaly(m):
        return (1-LAWS[law])*b.delta(b.angle(h*m,k),k)
    bind = anomaly(BINDING[role])
    neutral = b.NEUTRON*(anomaly(b.NEUTRON)-bind)
    parts = (P,E) if charged == "split" else (P+E,)
    charged_sum = sum(x*(anomaly(x)-bind) for x in parts)
    return float(bind),float(neutral),float(charged_sum-neutral)


def read(h,k,role,charged,law):
    bind,neutral,contrast = charges(h,k,role,charged,law)
    # The alloy table supplies differences only. Bound the exact mean
    # acceleration correction assuming 0 <= Z/u <= B/u <= 1.1 in each body.
    bound = abs(bind)+1.1*max(abs(neutral),abs(neutral+contrast))
    if bound >= 1:
        raise ValueError("unbounded mean response")
    out = {}
    for pair,(db,dz) in DESIGN.items():
        obs = OBS[pair.removesuffix("-alt")]
        estimate = (db*neutral+dz*contrast)*10.**(-int(obs["unit_power"]))
        def point(p):
            return b.measured(float(obs["eta"]),p,records.uncertainty(obs),1.96)
        low,high = sorted((estimate/(1-bound),estimate/(1+bound)))
        out[pair] = dict(nominal=point(estimate),low=point(low),high=point(high))
    return out


def evaluate(k,role,charged,law):
    cache = {}
    def at(h):
        if h not in cache:
            cache[h] = read(h,k,role,charged,law)
        return cache[h]
    def margin(h,pair,which):
        row = at(h)[pair]
        if which=="nominal":
            return abs(row["nominal"]["z"])-1.96
        a,b = row["low"]["z"],row["high"]["z"]
        return (max(-a,b) if which=="all" else max(a,-b))-1.96
    cuts = {}
    grid = np.r_[0.,np.geomspace(1.e-9,CAP,145)]
    for pair in DESIGN:
        result = {}
        for mode in ("all","nominal","any"):
            def gap(h):
                return margin(h,pair,mode)
            ok = np.array([gap(h)<=0 for h in grid])
            changes = np.flatnonzero(ok[1:]!=ok[:-1])
            result[mode] = [float(brentq(gap,grid[i],grid[i+1],xtol=1.e-18)) for i in changes]
        cuts[pair] = result
    def first(keys,mode="all"):
        return min([CAP]+[cuts[key][mode][0] for key in keys if cuts[key][mode]])
    ground = ("Be-Ti","Rb85-Rb87")
    primary = ground+("Ti-Pt",)
    holdouts = {"ground_to_flight":ground, "bulk_to_rb":("Be-Ti","Ti-Pt"),
                "satellite_alone":("Ti-Pt",), "common":primary,
                "alternate":("Be-Ti-alt","Rb85-Rb87","Ti-Pt")}
    forecasts = {}
    for name,pairs in holdouts.items():
        h = first(pairs)
        forecasts[name] = dict(h=h, seconds=h*b.T_UNIT, capped=h==CAP,
                               any_h=first(pairs,"any"),readings=at(h),
                               charges=charges(h,k,role,charged,law))
    return dict(crossings=cuts,forecasts=forecasts,reference=at(0.),
                fixed=at(.0001),at_cap=at(CAP))


def trial(profile,role,charged):
    name,n = profile.split("-")
    k = b.kernel(b.weights(int(n),name))
    return dict(key=[profile,role,charged],
                cases={law:evaluate(k,role,charged,law) for law in LAWS})


def reduce(packets):
    todo = set(product(PROFILES,BINDING,CHARGED))
    rows,summary = {},{}
    for p,files in packets:
        a = files["constituents.json"]
        key = tuple(p[k] for k in ("profile","role","charged"))
        if key not in todo or key != tuple(a["key"]) or set(a["cases"])!=set(LAWS):
            raise ValueError("wrong material combination")
        todo.remove(key)
        for law,case in a["cases"].items():
            f = case["forecasts"]
            label = "/".join(key+(law,))
            rows[label] = case
            summary[label] = dict(seconds=f["common"]["seconds"],capped=f["common"]["capped"],
                        alternate=f["alternate"]["seconds"],ground=f["ground_to_flight"]["seconds"],
                        flight_z=f["ground_to_flight"]["readings"]["Ti-Pt"]["nominal"]["z"],
                        bulk=f["bulk_to_rb"]["seconds"],
                        rb_z=f["bulk_to_rb"]["readings"]["Rb85-Rb87"]["nominal"]["z"])
    if todo:
        raise ValueError("incomplete")
    return dict(summary=summary,rows=rows,calibration=DESIGN,observations=OBS,
                unit_seconds=b.T_UNIT,cap=CAP,binding=BINDING)


if __name__ == "__main__":
    if sys.argv[1] == "reduce":
        from rip_queue.parallel_reductions import parents
        packets, hashes = parents("capacity-constituents")
        evidence("readings",dict(reduce(packets),inputs=hashes))
    else:
        from . import test_constituents
        suite = unittest.defaultTestLoader.loadTestsFromModule(test_constituents)
        if not unittest.TextTestRunner().run(suite).wasSuccessful():
            raise ValueError("material checks")
        evidence("constituents",trial(*sys.argv[1:]))
    verdict("diagnostic")
