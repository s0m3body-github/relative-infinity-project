"""Resolve the 140-degree transfer across seven nested angular target spaces."""

import json
from pathlib import Path
import sys
import numpy as np
from quantum.electron_current.collision_light import readout
from .backward_comparison import intervals
from .matrix_witness import direct
from .pair_matrix import sector
from .parallel_reductions import parents
from .science import evidence, verdict
from .shape_beams import scale, LAW, use_rows
from .shape_energy_scan import GROUPS, high_block
from .target_response import BASE, settings

LEVELS = {"34": BASE,"g2": (*BASE,2),"g4": (*BASE,4),"g6": (*BASE,6),
          "h2": (*BASE,6,2),"h4": (*BASE,6,4),"angular": (*BASE,6,6)}
LOW = "hydrogen-ladder-low"
HIGH = ("hydrogen-ladder-inner","hydrogen-ladder-outer")
COUNT = "hydrogen-ladder-counts"
BLOCKS = {"full":None, "singlet-P-off":(1,0),"triplet-P-off":(1,1),"singlet-D-off":(2,0)}


def witnesses():
    return json.loads(Path(__file__).with_name("shape_beam_witnesses.json").read_bytes())


def lower(model, energy, j):
    cfg = settings(LEVELS[model])
    w = sector(model,energy,j,cfg=cfg)
    checks = {}
    for law,seed in witnesses().items():
        par = (np.array(seed["strengths"])*scale(law,energy)).tolist()
        cal = dict(model="joint",energy=54.4,best={"spin-matrix":dict(strengths=par,score=seed["score"])})
        result = direct(w,cal,"joint",cfg=cfg)
        checks[law] = dict(columns=result["check"]["columns"], seed=seed["sha256"],
                           parameters=par, max_open_defect=result["max_open_defect"],
                           flux=result["check"]["flux_defect"])
    return dict(model=model,energy=energy,j=j,target=w["target"],base=w["base"]["columns"],
                base_flux=w["base"]["flux_defect"],checks=checks)


def switch_off(base,fitted,spin):
    if spin not in (0,1):
        raise ValueError("Invalid spin channel")
    cols = []
    for old,new in zip(base,fitted,strict=True):
        if old[:2]!=new[:2] or old[4]!=new[4]:
            raise ValueError("Different orbital channels or Born subtraction")
        c = list(new)
        c[2+spin] = old[2+spin]
        cols.append(c)
    return cols


def values(packet,energy,rows):
    readings = {}
    for angle in sorted({r["angle"] for r in rows}):
        t = readout.intensities(packet,energy,angle)
        t["s_over_p"] = t["two_s"]/t["two_p"]
        readings[angle] = t
    y = np.array([readings[r["angle"]][r["channel"]] for r in rows])
    return readings,y


def score(y,rows,focal):
    lo,hi = intervals(rows)
    obs = np.array([r["data"]["observed"] for r in rows])
    passed = (lo<=y)&(y<=hi)
    signed = (y-obs)/np.where(y>=obs,hi-obs,obs-lo)
    ref = np.array([np.nan if r.get("reference") is None else r["reference"] for r in rows])
    priority = (lo<=ref)&(ref<=hi)
    return dict(predictions=y.tolist(),signed_widths=signed.tolist(),
                focal_pass=int(passed[focal].sum()),focal_total=len(focal),
                worst_focal=float(max(abs(signed[focal]))),
                priority_pass=int((priority&passed).sum()),priority_total=int(priority.sum()))


def reduce(model,energy):
    pk,hashes = parents((LOW,*HIGH,"hydrogen-matrix-detector","hydrogen-beam-witness-score"),
                        revision_group=lambda p: ("ours" if "block" in p or "j" in p
                                                   else "witness" if "law" in p else "rows"))
    low = sorted([f["ladder-low.json"] for _,f in pk if "ladder-low.json" in f],key=lambda r:r["j"])
    high = [f["ladder-high.json"] for _,f in pk if "ladder-high.json" in f]
    if ([r["j"] for r in low]!=[0,1,2] or sorted(r["block"] for r in high)!=list(range(len(GROUPS))) or
        any((r["model"],r["energy"])!=(model,energy) for r in low+high)):
        raise ValueError("Incomplete angular target")
    (record,) = [f["matrix-detector.json"] for _,f in pk if "matrix-detector.json" in f]
    if (record["model"],record["energy"])!=("34",energy):
        raise ValueError("Missing common measured table")
    rows = record["rows"]
    focal = [rows.index(r) for r in use_rows(record)]
    baseline = {str(r["j"]):dict(columns=r["base"]) for r in low}
    flux = max(max(r["base_flux"]) for r in low)
    for r in high:
        if set(r["sectors"])!=set(map(str,GROUPS[r["block"]])):
            raise ValueError("Mismatched high partial wave")
        for j,d in r["sectors"].items():
            baseline[j] = dict(columns=d["columns"])
            flux = max(flux,*d["flux_defect"])
    if set(baseline)!=set(map(str,range(113))) or flux>2e-6:
        raise ValueError("Incomplete or flux-unbalanced baseline")
    archived = [f["beam-score.json"] for _,f in pk if "beam-score.json" in f]
    if sorted(r["law"] for r in archived)!= (sorted(LAW) if model in ("34","angular") else []):
        raise ValueError("Incorrect endpoint controls")
    packet = dict(settings={"lmax":112},target=low[0]["target"],partials={str(energy):baseline})
    null,y = values(packet,energy,rows)
    result = dict(base=score(y,rows,focal),base_at_140=null.get(140),max_base_flux=flux,
                  model=model,counts=LEVELS[model],energy=energy,measurements=rows,inputs=hashes,laws={})
    for law,seed in witnesses().items():
        if any(r["checks"][law]["seed"]!=seed["sha256"] for r in low):
            raise ValueError("Wrong incoming interaction")
        group = result["laws"][law] = dict(max_open_defect=max(r["checks"][law]["max_open_defect"] for r in low))
        for mode,off in BLOCKS.items():
            cols = dict(baseline)
            for r in low:
                fitted = r["checks"][law]["columns"]
                if off and off[0]==r["j"]:
                    fitted = switch_off(r["base"],fitted,off[1])
                cols[str(r["j"])] = dict(columns=fitted)
            readings,y = values(dict(packet,partials={str(energy):cols}),energy,rows)
            group[mode] = dict(**score(y,rows,focal),at_140=readings.get(140))
            if archived and mode=="full":
                (old,) = [r for r in archived if r["law"]==law]
                def measurement_keys(table):
                    return [(r["panel"],r["channel"],r["angle"],r["data"],r["bars"]) for r in table]
                if ((old["model"],old["energy"],old["seed"])!=(model,energy,seed["sha256"]) or
                    measurement_keys(old["measurements"])!=measurement_keys(rows)):
                    raise ValueError("Incorrect detector for endpoint verification")
                diff = float(max(abs(y-old["prediction"])/(1+abs(y))))
                if diff>1e-7:
                    raise ArithmeticError("Endpoint differs from the archived direct detector")
                group["endpoint_defect"] = diff
    return result


def summarize(energy):
    packets,hs = parents(COUNT)
    records = {p["model"]:f["ladder-counts.json"] for p,f in packets}
    if set(records)!=set(LEVELS) or any(r["model"]!=m or r["energy"]!=energy for m,r in records.items()):
        raise ValueError("Incomplete target ladder")
    return dict(energy=energy,inputs=hs,sequence=list(LEVELS),targets={
        m:{law:{mode:{k:r["laws"][law][mode][k] for k in ("at_140","focal_pass","focal_total","worst_focal")}
                for mode in BLOCKS} for law in LAW} for m,r in records.items()})


if __name__=="__main__":
    mode,*args=sys.argv[1:]
    if mode=="summary":
        result=summarize(float(args[0]))
    else:
        model,e,*rest=args
        energy=float(e)
        if mode=="low":
            result=lower(model,energy,int(rest[0]))
        elif mode=="high":
            result=high_block(model,energy,int(rest[0]),cfg=settings(LEVELS[model]))
        elif mode=="counts":
            result=reduce(model,energy)
        else:
            raise ValueError(mode)
    evidence("ladder-"+mode,result)
    verdict("diagnostic")
