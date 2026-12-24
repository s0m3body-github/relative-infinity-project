"""Evaluate the frozen histories using both new and archived, verified exposures."""
import json
from itertools import product
from pathlib import Path
import sys
import numpy as np

from rip_queue.science import evidence, verdict
from rip_queue.study_inputs import plans, load
from .... import study as s
from ..analysis import combine
from ..series.measurement import reference, CASES
from .analysis import ROOT
from .paths import OFFSETS, PANELS, policies, settings


def read(folder,name):
    return json.loads((folder/(name+".json")).read_text())


def required(panel):
    """Pin the exact three fixed-depth controls for each comparison."""
    base=ROOT.parent
    if panel in ("early","curve","slopes","mirror"):
        series=base/"series"
        names=["light-"+("early" if panel=="mirror" else panel)]
        extra=[r for r in read(series,"interim") if r["parameters"]["drive"] in PANELS[panel]]
        return plans(series,names,extra)
    levels={"fine":["finehalf","lower","higher"],"clock":["finequarter"],"space":["finest"]}[panel]
    names=[] if panel=="fine" else ["beam-"+panel]
    extra=[r for r in read(base,"interim") if r["parameters"]["level"] in levels]
    return plans(base,names,extra)


def archives(panel,packets,spec):
    out={d:{} for d in PANELS[panel]}
    for j,item in packets.items():
        kind=spec[j]["recipe"]
        if kind.startswith("order-"):
            continue
        r=item["summary.json"]
        if kind=="light-reuse":
            if r["drive"]!=spec[j]["parameters"]["drive"]:
                raise ValueError("nominal label")
            out[r["drive"]][0]=r["controls"]
        else:
            for label,drives in r["rows"].items():
                if label in ("finehalf","finequarter","finest"):
                    i=0
                elif label in ("lower","higher"):
                    i={"lower":-3,"higher":3}[label]
                elif label.endswith(("-3","+3")):
                    i=int(label[-2:])
                elif label.endswith(("-1","+1")) and kind in ("beam-clock-score","beam-space-score"):
                    continue
                else:
                    raise ValueError(label)
                for d,groups in drives.items():
                    if d not in out:
                        continue
                    if i in out[d]:
                        raise ValueError("duplicate fixed branch")
                    out[d][i]=groups
    ref=reference()
    for d,controls in out.items():
        if set(controls)!=set(OFFSETS):
            raise ValueError("missing fixed illumination")
        for i,models in controls.items():
            for law in ("wave","local"):
                v=models[law]
                if v["phase"]!=s.samples(d) or abs(v["depth"]-settings(panel,d)["l"]*(1+i/100))>1.e-10:
                    raise ValueError("mismatched archived exposure")
                if i==0 and panel in ("early","curve","slopes","mirror"):
                    for p in s.PREPS:
                        a=v["cases"][p]["score"]
                        b=ref[p+"/"+law]["rows"][d]["fit"]
                        if abs(a["predicted"]-b["predicted"])>2.e-6 or a["within_two"]!=b["within_two"]:
                            raise ValueError("lost archived camera result")
    return out


def evaluate(d,new,old,mirror=False):
    """Read mixtures of densities. Never average fitted centres."""
    reports={}
    keys=[(i,j,str(i)+"/"+str(j)) for i,j in product(OFFSETS,repeat=2)]
    cut=len(s.samples(d))//2
    for law,rows in new.items():
        reused=[]
        for i in OFFSETS:
            key=str(i)+"/"+str(i)
            if key not in rows:
                if mirror or law=="zero":
                    raise ValueError("missing adverse control")
                rows[key]=dict(pixels=old[i][law]["pixels"],steps=old[i][law]["steps"],
                               work={p:0. for p in s.PREPS})
                reused.append(key)
        if set(rows)!={k for i,j,k in keys} or len({r["steps"] for r in rows.values()})!=1:
            raise ValueError("inconsistent paths or clocks")
        measurements={}
        for p in s.PREPS:
            values={}
            for name,joint in policies().items():
                pairs=[(k,float(w)) for (_,_,k),w in zip(keys,joint.ravel(),strict=True) if w]
                image=combine([rows[k]["pixels"][p] for k,w in pairs],[w for k,w in pairs])
                reading=s.display(d,[{p:image}],p)
                sign=-1 if mirror else 1
                values[name]=dict(fit=reading["score"],raw=reading["raw_score"],
                    lab=sign*reading["score"]["predicted"],width=reading["width"],
                    width_ok=reading["width_ok"],tail=reading["tail"],edge=reading["max_edge"],
                    image=reading["image"],action=reading["action"],moment=reading["moment"],
                    side=reading["side"],alternatives=reading["alternatives"],
                    work=sum(w*rows[k]["work"][p] for k,w in pairs))
                if name=="nominal":
                    # Preserve the original separate numerical setup, even for
                    # the local branches using a common step chosen for all depths.
                    continue
                # Marginals are equal before the change. The archived wave
                # preparations may differ by eigensolver roundoff.
                for field in ("image","moment","side"):
                    np.testing.assert_allclose(values[name][field][:cut+1],
                           values["fixed"][field][:cut+1],atol=2.e-5,rtol=0.)
            contrasts={}
            for left,right in (("cycle","reverse"),("redraw","fixed"),("opposite","fixed"),
                               ("undirected","fixed"),("fixed","nominal")):
                a,b=values[left],values[right]
                contrasts[left+"-"+right]=dict(
                    fit=a["fit"]["predicted"]-b["fit"]["predicted"],z=a["fit"]["z"]-b["fit"]["z"],
                    raw=a["raw"]["predicted"]-b["raw"]["predicted"],
                    side=a["side"][-1]-b["side"][-1],work=a["work"]-b["work"],
                    camera=(np.array(a["image"])-b["image"]).tolist(),
                    action=(np.array(a["action"])-b["action"]).tolist())
            archived=None
            if law!="zero":
                packed=combine([old[i][law]["pixels"][p] for i in OFFSETS],[.25,.5,.25])
                control=s.display(d,[{p:packed}],p)
                original=old[0][law]["cases"][p]["score"]
                archived=dict(nominal=original,fixed=control["score"],
                    fixed_change=values["fixed"]["fit"]["predicted"]-control["score"]["predicted"],
                    nominal_change=values["nominal"]["fit"]["predicted"]-original["predicted"])
            measurements[p]=dict(policies=values,contrasts=contrasts,archived=archived)
        reports[law]=dict(cases=measurements,reused=reused,steps=rows["0/0"]["steps"],
            max_error=max(r.get("max_error",0.) for r in rows.values()),
            max_residual=max(r.get("max_residual",0.) for r in rows.values()),
            work={k:r["work"]["equal"] for k,r in rows.items()})
    return reports


def group(panel):
    name="order-"+panel
    expected=plans(ROOT,[name],[])
    job=next(iter(expected))
    expected.update(required(panel))
    packets,hashes=load(expected)
    data=packets[job]["summary.json"]
    if data["panel"]!=panel or set(data["rows"])!=set(PANELS[panel]):
        raise ValueError("wrong speed or grid")
    fixed=archives(panel,packets,expected)
    results={}
    for d,v in data["rows"].items():
        if set(v)!=({"wave","local","zero"} if d in ("5","15") else {"wave","local"}):
            raise ValueError("incomplete controls")
        results[d]=evaluate(d,v,fixed[d],panel=="mirror")
    return dict(panel=panel,inputs=hashes,results=results)

def report(groups):
    """Report all signs and changes in the original measurement units."""
    main={}
    for section in ("early","curve","slopes"):
        if section in groups:
            main.update(groups[section])
    if set(main)!=set(CASES):
        raise ValueError("eleven distinct controls required")
    scores={}
    for p,law in product(s.PREPS,("local","wave")):
        prior={d:v[law]["cases"][p]["archived"] for d,v in main.items()}
        for name in policies():
            points={d:v[law]["cases"][p]["policies"][name] for d,v in main.items()}
            key="/".join([name,p,law])
            z={d:r["fit"]["z"] for d,r in points.items()}
            def delta(ref):
                return {d:abs(z[d])-abs(prior[d][ref]["z"]) for d in points}
            scores[key]=dict(signed_z=z,
                missed=[d for d,r in points.items() if not r["fit"]["within_two"]],
                raw_missed=[d for d,r in points.items() if not r["raw"]["within_two"]],
                widths_outside=[d for d,r in points.items() if not r["width_ok"]],
                lost_nominal=[d for d,r in points.items()
                              if prior[d]["nominal"]["within_two"] and not r["fit"]["within_two"]],
                change_abs_z_vs_nominal=delta("nominal"),
                change_abs_z_vs_fixed=delta("fixed"),
                mean_abs_z=float(np.mean([abs(v) for v in z.values()])),
                other_nine_mean_abs_z=float(np.mean([abs(v) for d,v in z.items() if d not in ("5","15")])),
                worst_tail=max(v["tail"] for v in points.values()),
                worst_edge=max(v["edge"] for v in points.values()))
    signals={}
    for d,values in main.items():
        signals[d]={}
        for name in values["wave"]["cases"]["equal"]["contrasts"]:
            pair={law:values[law]["cases"]["equal"]["contrasts"][name] for law in ("local","wave")}
            pair["local_minus_wave"]=pair["local"]["fit"]-pair["wave"]["fit"]
            signals[d][name]=pair
    return dict(scores=scores,signals=signals)


def refinements(groups):
    comparisons={}
    for d,p in product(("5","15"),s.PREPS):
        panels={k:groups[k][d] for k in ("early","mirror","fine","clock","space")}
        for label in panels["early"]["wave"]["cases"][p]["contrasts"]:
            by={}
            for key,rows in panels.items():
                points={law:r["cases"][p]["contrasts"][label] for law,r in rows.items()}
                by[key]=dict(records=points,
                    law_gap=points["local"]["fit"]-points["wave"]["fit"],
                    origin_change=points["zero"]["fit"]-points["local"]["fit"])
            def shifts(name):
                return {k:by[a][name]-by[b][name] for k,a,b in (
                    ("time","clock","fine"),("space","space","fine"),
                    ("grid_and_stencil","fine","early"),("reflection","mirror","early"))}
            stability={}
            for law in ("wave","local"):
                x={k:v["records"][law]["fit"] for k,v in by.items()}
                stability[law]=dict(time=x["clock"]-x["fine"],space=x["space"]-x["fine"],
                    mirror=x["mirror"]-x["early"],min_fit=min(x.values()),max_fit=max(x.values()),
                    same_sign=bool(min(x.values())>0 or max(x.values())<0))
            comparisons["/".join([d,p,label])]=dict(panels=by,changes=stability,
                         gap_changes=shifts("law_gap"),origin_changes=shifts("origin_change"))
    return comparisons


def joined():
    # The handoff adds the final assessment itself to the job manifest.
    extras=read(ROOT,"pilots")+read(ROOT,"interim")+[
        r for r in read(ROOT,"joins") if r["recipe"]=="order-compare"]
    spec=plans(ROOT,[],extras)
    packets,hashes=load(spec)
    groups={}
    for job,files in packets.items():
        r=spec[job]
        if r["recipe"]=="order-check":
            if files["checks.json"]["tests"]<19:
                raise ValueError("regression coverage")
        elif r["recipe"]=="order-pilot":
            data=files["exposure.json"]
            if not data["pilot"] or any(data[k]!=v for k,v in r["parameters"].items()):
                raise ValueError("pilot mismatch")
        elif r["recipe"]=="order-smoke":
            if files["validation.json"]["miniature"]["sectors"]!=72:
                raise ValueError("incomplete shortened test")
        elif r["recipe"]=="order-compare":
            data=files["comparison.json"]
            name=r["parameters"]["panel"]
            if (data["panel"]!=name or name in groups or sorted(data["inputs"])!=sorted(r["after"])
                    or set(data["results"])!=set(PANELS[name])):
                raise ValueError("inconsistent comparison")
            groups[name]=data["results"]
        else:
            raise ValueError("unexpected evidence")
    if set(groups)!=set(PANELS):
        raise ValueError("incomplete resolution audit")
    return dict(inputs=hashes,transfer=report(groups),refinements=refinements(groups),
                definitions={k:a.tolist() for k,a in policies().items()})


if __name__=="__main__":
    evidence("comparison",joined() if sys.argv[1]=="all" else group(sys.argv[1]))
    verdict("diagnostic")
