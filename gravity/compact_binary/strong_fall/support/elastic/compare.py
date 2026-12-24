"""Evaluate the mass-selected stars, adverse branches and shared optical controls."""
from itertools import product
import json
from pathlib import Path
from rip_queue.parallel_reductions import parents
from rip_queue.science import evidence,verdict
from rip_queue.data import sha
from .. import laws,review
from . import matter as m
from .campaign import BRACKETS,WHITE,GRID

PRIOR=Path(__file__).resolve().parents[1]/"results-20261221.json"


def match(a,b):
    if (a["law"],a["material"],a["axis"],b["axis"])!=(b["law"],b["material"],"radius","enthalpy"):
        raise ValueError("unmatched coordinates")
    if len(a["samples"])!=len(WHITE if a["material"]=="helium" else GRID):
        raise ValueError("partial mass sequence")
    rows=list(zip(a["samples"],b["samples"],strict=True))
    branches={}
    flags=[]
    for offset in map(str,BRACKETS):
        u,v=a["roots"][offset],b["roots"][offset]
        aligned=[r["rising"] for r in u]==[r["rising"] for r in v]
        if not aligned:
            flags.append("branch count "+offset)
        branches[offset]=[]
        if aligned:
            for x,y in zip(u,v):
                rows.append((x,y))
                branches[offset].append(dict(y,errors={k:abs(x[k]-y[k])
                   for k in ("closed","moment","radius_m","mass","optical_logg","stationary") if k in y}))
    def difference(k):
        return max(abs(x[k]-y[k]) for x,y in rows)
    def worst(k):
        return max(abs(t.get(k,0.)) for pair in rows for t in pair)
    metrics=dict(mass=difference("mass"),radius=max(abs(x["radius_m"]/y["radius_m"]-1) for x,y in rows),
                 closed_ppm=1e6*difference("closed"),virial=worst("virial_error"),
                 moment=worst("moment_error"),boundary=worst("boundary_error"))
    cuts=dict(mass=5e-6,radius=2e-6,closed_ppm=.02,virial=2.e-8,moment=2.e-8,boundary=2.e-9)
    flags.extend(k for k in cuts if metrics[k]>cuts[k])
    peak=max(r["mass"] for r in b["samples"])
    return dict(max_sampled_mass=peak,heavy_minus_2sigma=peak-1.94,
                branches=branches,flags=flags,errors=metrics)


def fall(star,wd,mode,campaigns):
    value=1e6*(wd[mode]/star[mode]-1)
    # Retain disagreement between coordinates and the independent identities.
    def interval(r):
        center=r[mode]
        error=r["errors"][mode]+(abs(r["moment"]-center) if mode=="closed" else 0.)
        return center-error,center+error
    lo,hi=interval(wd)
    x,y=interval(star)
    low,high=1e6*(lo/y-1),1e6*(hi/x-1)
    entries=[]
    for cut in campaigns:
        mid=float(cut["signed_center_ppm"])
        cap=float(cut["abs95_ppm"])
        status="outside" if low>cap or high<-cap else "inside" if low>=-cap and high<=cap else "straddles"
        entries.append(dict(value_minus_center=value-mid,gr_minus_center=-mid,status=status))
    return dict(ppm=value,dilute_ppm=1e6*(1/star[mode]-1),numerical_span=[low,high],bounds=entries)


def assess(law,gas,star,dwarf,limits,images):
    modes=("closed",) if law=="tov" else ("closed","stationary")
    examples=[]
    for a,b in product(map(str,BRACKETS),repeat=2):
        for i,s in enumerate(star["branches"][a]):
            for j,w in enumerate(dwarf["branches"][b]):
                gates=dict(resolved=not star["flags"] and not dwarf["flags"],
                    rising=s["rising"] and w["rising"],spin=s["spin_fraction"]<1,
                    companion=abs(w["optical_z"])<=2,heavy_sample=star["heavy_minus_2sigma"]>=0,
                    both_images=all(images.values()))
                scores={mode:fall(s,w,mode,limits) for mode in modes}
                examples.append(dict(offsets=[a,b],branch=[i,j],gates=gates,
                    signed_logg_z=w["optical_z"],scores=scores))
    def summarize(mode):
        primary=[r for r in examples if r["offsets"]==["0","0"]]
        covered=[r for r in primary if all(i["status"]=="inside" for i in r["scores"][mode]["bounds"])]
        return dict(all_mass_pairs=len(primary),timing_only=len(covered),
             through_material=sum(all(v for k,v in r["gates"].items() if k!="both_images") for r in covered),
             through_all=sum(all(r["gates"].values()) for r in covered))
    return dict(material=gas,flags=star["flags"]+dwarf["flags"],samples=examples,
                summary={k:summarize(k) for k in modes})


def main():
    packets,hashes=parents(("cells-star","cells-optics"))
    raw,sky={},{}
    for p,files in packets:
        if set(p)=={"law"}:
            row=files["optics.json"]
            if row["law"]!=p["law"] or set(row["s2"])!={"primary","correlated","flagged"}:
                raise ValueError("missing optical control")
            sky[p["law"]]=row
        else:
            row=files["curve.json"]
            if any(row[k]!=v for k,v in p.items()):
                raise ValueError("wrong material inputs")
            raw[p["law"],p["material"],p["axis"]]=row
    if set(raw)!=set(product(m.MODELS,m.MATERIALS,m.AXES)) or set(sky)!=set(laws.RINGS):
        raise ValueError("incomplete mass or image grid")
    prior=json.loads(PRIOR.read_bytes())
    limits=review.campaigns()
    if prior["campaigns"]!=limits:
        raise ValueError("changed pulsar controls")
    data={}
    for law in m.MODELS:
        if law in sky:
            image=sky[law]
            nominal={k:v["within68"] for k,v in image["priors"].items()}
        else:
            # TOV has the same isolated exterior as once1. Reuse its orbit and ray only.
            image=prior["laws"]["once1" if law=="tov" else law]
            nominal=image["nominal"]
            image={k:image[k] for k in ("shadow_percent","nominal","s2","image_variants_inside")}
        curve={gas:match(*(raw[law,gas,k] for k in m.AXES)) for gas in m.MATERIALS}
        data[law]=dict(curves=curve,exterior=image,
            comparisons={gas:assess(law,gas,star,curve["helium"],limits,nominal)
                         for gas,star in curve.items() if gas!="helium"})
    evidence("material",dict(inputs=hashes,prior_sha=sha(PRIOR),campaigns=limits,laws=data,
        note="All branches retained. The mass scan gives witnesses, not a certified maximum."))
    verdict("diagnostic")


if __name__=="__main__":
    main()
