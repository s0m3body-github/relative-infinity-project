"""Check the signed contrasts across frozen grids. Preserve calibration and readout alternatives."""
from pathlib import Path
import json
import sys
import numpy as np
from rip_queue.data import sha
from rip_queue.parallel_reductions import verified_steps
from rip_queue.science import evidence, verdict
from .. import review as prior, study as s
from . import phase


ROOT=Path(__file__).parent
read=prior.read


def load(group):
    specs={r["study"]:r for r in read(ROOT/"jobs.json")["studies"]}
    repairs={r["replaces"]:r for r in read(ROOT/"interim.json") if "replaces" in r}
    rows,hashes={},{}
    for key in read(ROOT/"groups.json")[group]:
        spec=specs["tube3-"+key]
        repair=repairs.get(spec["score"])
        job=repair["id"] if repair else spec["score"]
        revision=repair["revision"] if repair else spec["revision"]
        path=Path("/parents")/(job+".json")
        packet=read(path)
        r=packet["run"]
        src=packet["files"]["summary.json"]["data"]
        if (r["id"]!=job or r["revision"]!=revision
                or (repair and set(r["after"])!=set(repair["after"]))
                or r["recipe"]!=spec["study"]+"-score" or r["status"]!="completed"
                or not verified_steps(r,packet["receipts"])
                or len(src["inputs"])!=spec["total"]-1 or set(src["inputs"])!=set(r["after"])):
            raise ValueError("invalid study "+key)
        hashes[r["id"]]=sha(path)
        for level,data in src["rows"].items():
            if level in rows:
                raise ValueError("repeated level")
            rows[level]=data
    return rows,hashes


def signed(d,level,law,prep,item):
    v=item["cases"][prep]
    signal=-1. if level=="mirror" else 1.
    raw=signal*s.read(d,v["moment"][1:])
    fitted=signal*s.read(d,v["image"][1:])
    if abs(signal*fitted-v["score"]["predicted"])>1.e-10:
        raise ValueError("cycle rule")
    return dict(raw=raw,fit=s.measure(d,fitted),camera=fitted-raw,side=v["side"][-1],
                alternatives={k:signal*x for k,x in v["alternatives"].items()},
                depth=item["depth"],edge=v["max_edge"],steps=item["steps"],width=v["width"],
                width_ok=v["width_ok"],tail=v["tail"])


def primary(rows,old):
    out={}
    for level,drives in rows.items():
        for d,models in drives.items():
            if d in s.EXTRAS:
                continue
            r={law:signed(d,level,law,"equal",v) for law,v in models.items()}
            for law in prior.LAWS:
                ref=old["series"]["main/equal/"+law]["rows"][d]["measured"]
                r[law]["shift_from_original"]=r[law]["fit"]["predicted"]-ref["predicted"]
            r["gap"]=r["local"]["fit"]["predicted"]-r["wave"]["fit"]["predicted"]
            r["side_gap"]=r["local"]["side"]-r["wave"]["side"]
            if "zero" in r:
                r["offset_shift"]=r["zero"]["fit"]["predicted"]-r["local"]["fit"]["predicted"]
            if "history" in models["wave"]:
                h=models["wave"]["history"]
                r["history"]=h
                r["final_loss"]=h["loss_local"][-1]
                r["max_loss"]=max(h["loss_local"])
                r["final_tv"]=h["z_tv_local"][-1]
                if "loss_zero" in h:
                    r["origin_loss"]=h["loss_zero"][-1]
            out.setdefault(d,{})[level]=r
    return out


def refinements(records):
    out={}
    for d,by in records.items():
        def v(level,k):
            return by[level][k]["fit"]["predicted"] if k in prior.LAWS else by[level][k]
        info={}
        for a,b in (("half","quarter"),("finehalf","finequarter"),("half","finehalf"),
                    ("finehalf","axial"),("finehalf","lateral"),("finehalf","finest"),
                    ("finehalf","lower"),("finehalf","higher"),("finehalf","rescaled"),
                    ("half","mirror"),("transfer","transferfine")):
            if a not in by or b not in by:
                continue
            keys=["local","wave","gap","side_gap","offset_shift","final_loss","max_loss","final_tv","origin_loss"]
            info[b+" minus "+a]={k:v(b,k)-v(a,k) for k in keys if k in by[a] and k in by[b]}
        if {"finehalf","axial","lateral","finest"}<=by.keys():
            info["mixed_grid_difference"]={k:v("finest",k)-v("axial",k)-v("lateral",k)+v("finehalf",k)
                                          for k in ("local","wave","gap","side_gap","final_loss")}
        out[d]=info
    return out


def full_curve(rows):
    if not {"half","dense","transfer"}<=rows.keys():
        return {}
    mapping={d:l for l in ("half","dense","transfer") for d in rows[l]}
    if set(mapping)!=set(prior.DRIVES):
        raise ValueError("incomplete curve")
    out={}
    for p in s.PREPS:
        for law in prior.LAWS:
            data={d:signed(d,mapping[d],law,p,rows[mapping[d]][d][law]) for d in prior.DRIVES}
            out[p+"/"+law]=dict(rows=data,missed=[k for k,x in data.items() if not x["fit"]["within_two"]],
                    raw_missed=[k for k,x in data.items() if not s.measure(k,x["raw"])["within_two"]],
                    widths_outside=[k for k,x in data.items() if not x["width_ok"]],
                    mean_abs_z=float(np.mean([abs(v["fit"]["z"]) for v in data.values()])))
    return out


def long_traces(rows):
    if "outer" not in rows:
        return {}
    orig=read(ROOT/"original.json")["data"]["rows"]
    out={}
    for law in prior.LAWS:
        records={}
        for level in ("original","outer","far","outertime"):
            if level!="original" and level not in rows:
                continue
            cases={}
            for d in ("weak","strong"):
                key=d+"/"+law+"/"
                base=orig[key+"equal"]
                data=base if level=="original" else rows[level][d][law]
                c=data["case"] if level=="original" else data["cases"]["equal"]
                profile=data["profiles"]
                fit=profile["fits"]
                obs=np.array([v[0] for v in s.observations(d)])
                widths=np.array([v[1] for v in s.observations(d)][1:])
                raw=np.asarray(c["moment"])
                pix=np.asarray(fit["normal"]["pixel"])
                img=np.asarray(c["image"])
                zz=(img[1:]-obs[1:])/widths
                cases[d]=dict(observed=obs.tolist(),widths=widths.tolist(),raw=raw.tolist(),pixel=pix.tolist(),
                    image=img.tolist(),raw_z=((raw[1:]-obs[1:])/widths).tolist(),z=zz.tolist(),
                    outside=[i+1 for i,v in enumerate(zz) if abs(v)>2],
                    pixel_minus_raw=(pix-raw).tolist(),fit_minus_pixel=(img-pix).tolist(),
                    skew=fit["normal"]["skew"],edge=profile["edge"],max_edge=c["max_edge"],
                    shift_from_original=(img-np.asarray(base["case"]["image"])).tolist(),
                    detector_endpoints={k:v["image"][-1] for k,v in fit.items()},
                    preparations={p:(orig[key+p]["case"] if level=="original" else data["cases"][p])["image"][-1]
                                  for p in s.PREPS})
            contrast={k:(np.array(cases["strong"][k])-cases["weak"][k]).tolist()
                      for k in ("observed","raw","image","pixel")}
            records[level]=dict(**cases,strong_minus_weak=contrast)
        out[law]=records
    return out


def review(group):
    rows,hashes=load(group)
    old=read(ROOT.parent/"complete.json")["data"]
    records=primary(rows,old)
    return dict(group=group,inputs=hashes,original=sha(ROOT.parent/"complete.json"),
                old_profiles=sha(ROOT/"original.json"),maps=phase.phase(),
                individual=records,changes=refinements(records),full=full_curve(rows),long=long_traces(rows))


if __name__=="__main__":
    evidence("comparison",review(sys.argv[1]))
    verdict("diagnostic")
