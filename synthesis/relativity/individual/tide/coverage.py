"""Independent experiment-level view. Never update a registered measurement decision."""
from collections import Counter, defaultdict
from fractions import Fraction as F
import json
from pathlib import Path
import unittest

from rip_queue.data import sha
from rip_queue.science import evidence, verdict
from synthesis.consolidation import ledger
from .. import brown as r, original, shadow
from . import sensor as d, source

HERE = Path(__file__).parent
PRIOR = HERE.parent/"spin/inertia/diagnostics"
INPUTS = (HERE/"coverage.py", HERE/"test_coverage.py", HERE/"result.json", HERE/"optical.json",
          HERE/"regression.json", PRIOR/"matched.json", PRIOR/"edition.json",
          HERE.parent/"shadow.json", original.LEDGER)


def read(name):
    return json.loads((HERE/name).read_bytes())


def brown_pass(rec):
    archive = rec["original"]
    base = archive["original"]
    old = base["prior_prompt_witness"]
    z = rec["inputs_by_calibration"]["inherited"]
    b = z["bounds"]
    if (archive["survey"]!=r.band() or base["brown_optical_calibration"]!=list(map(list,r.c.BROWN))
        or base["original_optical_calibration"]!=list(map(list,r.c.BROAD))
        or old["masses"]!=[.277,.52] or old["radii"]!=[r.EC.R1,r.EC.R2]
        or old["spin"]!=0 or old["share"]!=.25 or base["spin_range"]!=[0,1]
        or b["state"]!=[*old["masses"],*old["radii"],84.4]
        or [base[k] for k in ("raw_count","usable","nights")]!=[1475,1340,539]):
        return False
    model = source.circular(r.P,old["masses"],old["radii"],0)
    if any(abs(u-v)>1.e-10 for k in ("seconds","weights")
           for u,v in zip(model[k],z["contacts"][k],strict=True)):
        return False
    if not (abs(model["fixed"]-old["rate"])<1.e-10 and
            abs(model["tidal"]-old["reference"])<1.e-10 and
            r.band()[0]<=old["reference"]<=r.band()[1]<base["brown_compressed_enclosure"][0]):
        return False
    low,high = map(F,r.band())
    check = d.evaluation(b["state"])
    for state in (check,b):
        for band in ("zero","every"):
            interval = r.I.raw(*state["dyadic96"][band])
            if not low<=interval.low<=interval.high<=high:
                return False
        if not (state["optical"] and state["zero_pass"] and state["eight"]
                and not state["eleven_possible"]):
            return False
    return (not rec["inputs_by_calibration"]["central"]["bounds"]["zero_pass"]
            and not z["signed"]["fixed"]["survey"] and z["signed"]["reference"]["survey"]
            and rec["inherited_recovered"] and tuple(rec["preparations"])==r.PREPS)


def resolve(rows,tidal,exterior):
    direct = {v["case"] for v in rows if v["scope"]=="case" and v["candidate"]}
    entries,unresolved,groups = [],[],defaultdict(Counter)
    keys = set()
    for v in rows:
        key = (v["case"],v["scope"],v["setting"])
        if key in keys or not v["reference"]:
            raise ValueError("duplicate or unscored target")
        keys.add(key)
        kind,mechanism = "open", None
        if v["candidate"] and v["status"]=="pass":
            kind,mechanism = "direct", v["case"]
        elif v["status"]=="replayed" and v["replay"] in direct:
            kind,mechanism = "replacement", v["replay"]
        elif key==(shadow.CASES[0],"case","") and exterior and shadow.CASES[1] in direct:
            kind,mechanism = "replacement", shadow.CASES[1]
        elif key==(r.CASE,"calibration","Brown two-error optical masses, frozen quarter and one stellar return") and tidal:
            kind,mechanism = "conditional", "tidal direction at the inherited GR state"
        if kind=="open":
            unresolved.append(key)
        groups[v["scope"]][kind]+=1
        entries.append(dict(**v,coverage=kind,implementation=mechanism))
    return dict(by_scope=dict(groups),unresolved=unresolved,entries=entries)


def audit():
    release = ledger.ledger()
    replay = json.loads((PRIOR/"edition.json").read_bytes())
    if (release!=json.loads(original.LEDGER.read_bytes()) or not replay["match"]
        or replay["sources"]!=original.SOURCES):
        raise ValueError("wrong released comparison")
    result, optical = read("result.json"),read("optical.json")
    archive = json.loads((PRIOR/"matched.json").read_bytes())
    if optical["inputs"]!=archive["inputs"] or optical["files"]["result.json"]!=sha(HERE/"result.json"):
        raise ValueError("missing optical inputs")
    diagnostics = {}
    for stage,total in (("full",320),("fold",1280)):
        counts = optical["counts"][stage]
        if counts["eligible"]!=total:
            raise ValueError("incomplete optical comparison")
        diagnostics[stage] = {band:dict(gr=counts[band+"_prompt"],within=counts[band+"_covered"],
                   open=counts.get(band+"_open",0),shared_miss=counts[band+"_miss"])
                   for band in ("survey","eclipses2")}
    views = {}
    for prep in r.PREPS:
        subset = release["preparations"][prep]
        selected = subset["targets"]
        old = replay["values"][prep]
        if (old["drift"] or old["open_relativity"]!=[v for v in selected if v["status"]=="open"] or
            (old["cases"],old["passing"])!=(subset["cases"],subset["reference_passing"])):
            raise ValueError("target set changed")
        prior = r.simulator.evaluate(prep,r.CASE)[0]
        if (not r.same(prior,prep) or r.parity.alternate_controls(prior)[0][1:]!=(False,True)
            or prior["prior_prompt_witness"]!=result["original"]["original"]["prior_prompt_witness"]
            or prior["comparison"]["points"][0]["observed"]!=result["original"]["observed"]):
            raise ValueError("changed Brown comparison")
        s = shadow.compare(prep)
        good = (s["universal"]["inside"]==[False,True] and
                s["alternating"]["inside"]==s["standard"]["inside"]==[True,True])
        views[prep] = resolve(selected,brown_pass(result),good)
    if views[r.PREPS[0]]!=views[r.PREPS[1]]:
        raise ValueError("preparations differ")
    return dict(inputs={str(p.relative_to(HERE.parents[3])):sha(p) for p in (q.resolve() for q in INPUTS)},
                preparations=r.PREPS,edition=release["edition"],optics=diagnostics,
                **views[r.PREPS[0]])


if __name__=="__main__":
    suite = unittest.defaultTestLoader.loadTestsFromName(__package__+".test_coverage")
    tests = unittest.TextTestRunner().run(suite)
    if not tests.wasSuccessful():
        raise ValueError("coverage guard failed")
    summary = audit()
    evidence("summary",dict(tests=tests.testsRun,**summary))
    verdict("diagnostic" if not summary["unresolved"] else "gap")
