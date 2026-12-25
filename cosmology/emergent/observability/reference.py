"""Hidden orientation experiment. Bit zero denotes the positive sign."""
from fractions import Fraction as F
import json
from math import log
import unittest
import numpy as np
from rip_queue.data import sha
from rip_queue.science import evidence, verdict
from .local import AREA

ERROR = 1e-6
SEED = 20261225
SIZE = 20000
RATES = tuple(F(i,10) for i in [0,1,5,9,10])
LABELS = ("single","calibrated","match")


def law(kind, r):
    # P(calibration orientation, test orientation), ordered ++,+-,-+,--.
    q = 1-r
    if kind == "shared":
        return q, F(0), F(0), r
    if kind == "independent":
        return q*q, q*r, r*q, r*r
    if kind != "memory":
        raise ValueError(kind)
    return q/2, r/2, r/2, q/2


def choices(table):
    a,b,c,d = table
    return int(a+c < b+d), np.array([a<b,c<d],dtype=int)


def exact(table):
    # Enumerate both material signs before summing the best decision per record.
    mass = [[F(0),F(0)] for _ in range(4)]
    for idx, weight in enumerate(table):
        for sign in (0,1):
            mass[idx ^ sign][sign] += weight/2
    single = sum(max(mass[t][s]+mass[t+2][s] for s in (0,1)) for t in (0,1))
    return single, sum(max(row) for row in mass), sum(
        row[(i//2)^(i%2)] for i,row in enumerate(mass))


def forecast(kind,r):
    a = max(r,1-r)
    if kind == "independent":
        return a,a,r*r+(1-r)**2
    if kind == "shared":
        return a,F(1),F(1)
    return F(1,2),a,1-r


def bits(records, templates):
    return (abs(records-templates[1]) < abs(records-templates[0])).astype(int)


def decode(cal, test, templates, radius, table):
    pref, policy = choices(table)
    record = bits(test,templates)
    return (record ^ pref, record ^ policy[bits(cal,templates)],
            (abs(cal-test)>2*radius).astype(int))


def simulate(rng, templates, radius, table):
    signs = rng.integers(2, size=SIZE)
    orientations = rng.choice(4, size=SIZE, p=list(map(float,table)))
    cal = templates[orientations//2]+rng.uniform(-ERROR, ERROR, SIZE)
    shot = templates[(orientations%2)^signs]+rng.uniform(-ERROR, ERROR, SIZE)
    guesses = decode(cal, shot, templates, radius, table)
    return [int(np.count_nonzero(g==signs)) for g in guesses]


def first(gaps,limit):
    where = np.flatnonzero(gaps>limit)
    return float((where[0]+16)/8) if where.size else None


def channel(data,j):
    keys = [f"ref_{k}" for k in (j,16-j)]
    if any(data["rows"][k+"_fine"]["invalid"] for k in keys):
        raise ValueError("Invalid source for pair "+str(j))
    # No clock or centroid data are available to the decoder.
    signal = np.array([data["traces"][k] for k in keys])[:,16:,:2]
    error = np.array([data["allowances"][k] for k in keys])
    delta = signal[0]-signal[1]
    t,b = np.unravel_index(abs(delta).argmax(),delta.shape)
    gap = abs(delta).max(axis=1)
    radius = ERROR+float(max(error))
    info = dict(time=float((t+16)/8), channel="qs"[b], signed=float(delta[t,b]),
                allowance=error.tolist(), first=first(gap,2*ERROR+sum(error)),
                first_match=first(gap,4*radius), match_margin=float(gap[t]-4*radius))
    return signal[:,t,b], radius, info


def assess(data):
    flags, records, scores = [], {}, {}
    symmetry = float(abs(np.array(data["traces"]["ref_4"])[:,:2]-
                         np.array(data["traces"]["reverse_12"])[:,:2]).max())
    if symmetry>1e-8:
        flags.append("reversal")
    channels = {}
    for j in range(1,8):
        templates,radius,info = channel(data,j)
        if info["first"] is None or info["first_match"] is None:
            flags.append("margin "+str(j))
        records[str(j)] = info
        channels[str(j)] = templates,radius
    rng = np.random.default_rng(SEED)
    deviations = []
    for kind in ("shared","independent","memory"):
        for r in RATES:
            name = kind+"_"+str(r)
            table = law(kind,r)
            rates = exact(table)
            if rates != forecast(kind,r):
                flags.append("exact "+name)
            draws = {}
            for j,(templates,radius) in channels.items():
                counts = simulate(rng,templates,radius,table)
                draws[j] = dict(zip(LABELS,counts))
                for label,n,p in zip(LABELS,counts,rates):
                    diff = F(n,SIZE)-p
                    deviations.append((abs(diff), name,j,label,float(diff)))
                    if abs(diff)>F(1,50):
                        flags.append("draw "+name+" "+j+" "+label)
            scores[name] = dict(weights=list(map(str,table)), exact=dict(zip(LABELS,map(str,rates))),
                                correct=draws)
    _,name,j,label,v = max(deviations)
    return dict(flags=flags,records=records,symmetry=symmetry,scores=scores,
                max_deviation=dict(signed=v,case=name,rule=label,pair=j),
                nu_delta={str(r):-log(2*r-1)/2 for r in (.90,.95,.99)},
                seed=SEED,trials_per_cell=SIZE,source_flags=data["flags"])


if __name__ == "__main__":
    files = ("reference-forecast.md","public_reference_push.json","reference.py",
             "test_reference.py","selective_results.json","selective-forecast.md","seam_results.json")
    data = json.loads((AREA/"selective_results.json").read_bytes())
    suite = unittest.defaultTestLoader.loadTestsFromNames(
        [__package__+".test_"+m for m in ("reference","selective","local")])
    tests = unittest.TextTestRunner(verbosity=2).run(suite)
    result = assess(data)
    if not tests.wasSuccessful():
        result["flags"].append("tests")
    evidence("summary",dict(**result,sources={k:sha(AREA/k) for k in files},tests=tests.testsRun,
                             failures=[str(v[0]) for v in tests.errors+tests.failures]))
    verdict("gap" if result["flags"] else "diagnostic")
