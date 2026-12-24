"""Audit both depth profiles on every original reading without tuning by speed."""
import json
import sys
import numpy as np
from rip_queue.study_inputs import plans,load
from rip_queue.science import evidence,verdict
from ..analysis import evaluate
from ... import paired
from .... import study as s
from .measurement import CASES,ROOT,reference

GROUP={"early":"clock","curve":"curve","slopes":"slopes"}


def read(name):
    return json.loads((ROOT/(name+".json")).read_text())


def group(name):
    drives=[d for d,(_,tag) in CASES.items() if tag==GROUP[name]]
    extra=[r for r in read("interim") if r["parameters"]["drive"] in drives]
    spec=plans(ROOT,["light-"+name],extra+read("pilots"))
    packets,hashes=load(spec)
    raw={}
    base={}
    for j,item in packets.items():
        kind=spec[j]["recipe"]
        if kind=="light-reuse":
            record=item["summary.json"]
            d=spec[j]["parameters"]["drive"]
            if d!=record["drive"] or d in base:
                raise ValueError("Archived frames")
            base[d]=record["controls"]
        if kind=="light-"+name+"-score":
            raw=item["summary.json"]["rows"]
    if set(base)!=set(drives) or set(raw)!={"slow-3","slow+3"}:
        raise ValueError("Missing depth")
    ref=reference()
    rows={}
    for d in drives:
        samples={-3:raw["slow-3"][d],0:base[d],3:raw["slow+3"][d]}
        for i,models in samples.items():
            label=CASES[d][0] if not i else f"slow{i:+d}"
            q=paired.config(d,label)
            for k in ("local","wave"):
                if models[k]["depth"]!=q["l"] or models[k]["phase"]!=base[d][k]["phase"]:
                    raise ValueError("Mismatched setting")
        mixed=evaluate(d,samples)
        for p in s.PREPS:
            for k in ("local","wave"):
                original=ref[p+"/"+k]["rows"][d]["fit"]
                nominal=mixed["nominal"]["tests"][p][k]["fit"]
                if abs(nominal["predicted"]-original["predicted"])>2.e-6:
                    raise ValueError("Nominal drift")
        rows[d]=dict(mixed=mixed,endpoints={str(i):{k:r["cases"]["equal"]["score"]
                     for k,r in models.items() if k!="zero"} for i,models in samples.items()})
    return dict(name=name,inputs=hashes,rows=rows)


def joined():
    spec=plans(ROOT,[],[r for r in read("joins") if r["recipe"]=="light-compare"])
    packets,hashes=load(spec)
    rows={}
    for j,files in packets.items():
        part=files["comparison.json"]
        if (part["name"]!=spec[j]["parameters"]["series"] or
             sorted(part["inputs"])!=sorted(spec[j]["after"]) or rows.keys() & part["rows"].keys()):
            raise ValueError("Mixed transfer inputs")
        rows.update(part["rows"])
    if set(rows)!=set(CASES):
        raise ValueError("Missing measured controls")
    scores={}
    for f in ("nominal","thin_tails","broad"):
        for p in s.PREPS:
            for k in ("local","wave"):
                points={d:r["mixed"][f]["tests"][p][k] for d,r in rows.items()}
                key="/".join((f,p,k))
                scores[key]=dict(missed=[d for d,r in points.items() if not r["fit"]["within_two"]],
                    raw_missed=[d for d,r in points.items() if not r["raw"]["within_two"]],
                    widths_outside=[d for d,r in points.items() if not r["width_ok"]],
                    signed={d:r["fit"]["z"] for d,r in points.items()},
                    rest_mean_abs_z=float(np.mean([abs(v["fit"]["z"]) for d,v in points.items()
                                                   if d not in ("5","15")])),
                    mean_abs_z=float(np.mean([abs(v["fit"]["z"]) for v in points.values()])))
    for law in ("local","wave"):
        if scores["nominal/equal/"+law]["missed"]:
            raise ValueError("Prior nominal pass lost")
    return dict(inputs=hashes,scores=scores,rows=rows)


if __name__=="__main__":
    evidence("comparison",joined() if sys.argv[1]=="all" else group(sys.argv[1]))
    verdict("diagnostic")
