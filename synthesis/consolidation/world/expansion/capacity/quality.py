"""Audit local moment estimates on the archived grid without changing any clock."""
import json
from itertools import product
import sys
import unittest
from rip_queue.data import sha
from rip_queue.science import evidence, verdict
from synthesis.consolidation.shear.summarize import collect
from . import pair as p, grid, moments as m

NAME = "world-capacity-moments-run"
RECIPE = p.ROOT/"rip_queue/recipes"/(NAME+".json")
GRID = dict(part=json.loads(RECIPE.read_bytes())["parameters"]["part"]["choices"])
SOURCES = {**grid.SOURCES, "moments_grid":sha(RECIPE),
           **{k:sha(p.HERE/k) for k in ("moments.py","moments.md","test_moments.py",
                                       "grid_results.json","quality.py")}}
ORIGINAL = json.loads((p.HERE/"grid_results.json").read_bytes())
ALLOW = 1.e-11
BANDS = grid.CLOCKS["allowed_coefficients"]["microwave0"]
FIELDS = ("raw","g","bound","radius")
PARTS = ("whole","segment")


def trial(key):
    move,direction,order,name = key.split("_")
    k = int(order)
    case = ORIGINAL["cases"][key]
    out = []
    for old in case["rows"]:
        n,a,phase,mesh,mode = old[:5]
        for split in (False,True):
            rows = m.estimates(mode,case["z"],direction,k,a,mesh,n,phase,split)
            out.append({str(i):[x[v] for v in FIELDS] for i,x in rows.items()})
    return out


def count(table,n,part,label):
    return table.setdefault(str(n),{}).setdefault(part,{}).setdefault(label,dict(
        total=0,negative=0,clock_rows=0,optical=0,cavity=0,open_optical=0,open_cavity=0,
        open_both_or_either=0,loss_error=0.,slope_error=0.,largest_radius=0.))


def audit(data):
    flags,examples,counts,first,unresolved = [],{},{},{},[]
    baseline,excess,checked = 0.,0.,0
    for key in GRID["part"]:
        degree = 2*int(key.split("_")[2])
        rows = data[key,]["rows"]
        originals = ORIGINAL["cases"][key]["rows"]
        for (old,part),values in zip(product(originals,PARTS),rows,strict=True):
            n,a,phase,mesh,mode,loss,g,old_loss,old_g = old[:9]
            target = grid.membership(g)
            loc = [key,n,a,phase,mesh,mode,part]
            if part=="whole":
                baseline = max(baseline,abs(values["0"][0]-old_loss),abs(values["0"][1]-old_g))
            if set(map(int,values))!={0,1,2,4,degree}:
                raise ValueError("missing moment degree")
            resolved = []
            for label in ("0","1","2","4","full"):
                i = degree if label=="full" else int(label)
                raw,estimate,bound,radius = values[str(i)]
                clipped = min(.5,max(0.,raw))
                dl,dg = abs(clipped-loss),abs(estimate-g)
                excess = max(excess,dl-bound,dg-radius)
                if (max(dl-bound,dg-radius)>ALLOW or
                    (part=="segment" and label=="full" and max(dl,dg)>ALLOW)):
                    flags.append([*loc,label,"bound",dl,dg,bound,radius])
                s = count(counts,n,part,label)
                s["total"] += 1
                s["negative"] += int(raw < -ALLOW)
                s["loss_error"] = max(s["loss_error"],dl)
                s["slope_error"] = max(s["slope_error"],dg)
                s["largest_radius"] = max(s["largest_radius"],radius)
                if a!=1.:
                    continue
                s["clock_rows"] += 1
                signed = (estimate,-estimate)
                opened = False
                for j,(channel,band) in enumerate((("optical",BANDS["matched"]),("cavity",BANDS["cavity"]))):
                    result = m.decision(signed[j],radius+ALLOW,band)
                    if result is None:
                        s["open_"+channel] += 1
                        opened = True
                    elif result!=target[j]:
                        flags.append([*loc,label,channel,estimate,radius,g])
                    if grid.membership(estimate)[j]!=target[j]:
                        s[channel] += 1
                if opened:
                    s["open_both_or_either"] += 1
                else:
                    resolved.append(i)
            checked += 1
            if a==1.:
                bucket = first.setdefault(str(n),{}).setdefault(part,{})
                tag = str(min(resolved)) if resolved else "open"
                bucket[tag] = bucket.get(tag,0)+1
                if not resolved:
                    unresolved.append(loc)
                if (key in ("both_axis_4_near","apart_axis_4_root","rest_axis_1_axisgap") and
                    mode in ("111","101","000") and phase==0 and mesh==0 and n==128):
                    examples[key+"/"+part] = dict(g=g,old=old_g,values=values)
    for n,control in ORIGINAL["counts"].items():
        old = counts[n]["whole"]["0"]
        if any(old[k]!=control[k] for k in ("optical","cavity")) or old["clock_rows"]!=control["rows"]:
            flags.append([n,"decision replay"])
    if baseline>ALLOW or checked!=2*ORIGINAL["total"]:
        flags.append(["baseline",baseline,checked])
    return dict(flags=flags,first=first,unresolved=unresolved,counts=counts,examples=examples,
                checked=checked,baseline=baseline,excess=excess,allowance=ALLOW,fields=FIELDS)


def summary():
    if GRID!=grid.GRID or ORIGINAL["sources"]!=grid.SOURCES:
        raise ValueError("grid has changed")
    runs, inputs = collect(NAME,GRID,lambda x:x["sources"]==SOURCES)
    result = audit(runs)
    suite = unittest.defaultTestLoader.loadTestsFromName(__package__+".test_moments")
    tests = unittest.TextTestRunner(verbosity=2).run(suite)
    if not tests.wasSuccessful():
        result["flags"].append("tests")
    return dict(inputs=inputs,sources=SOURCES,tests=tests.testsRun,**result)


if __name__=="__main__":
    if len(sys.argv)>1:
        key = sys.argv[1]
        evidence("reading",dict(parameters=dict(part=key),sources=SOURCES,rows=trial(key)))
        verdict("diagnostic")
    else:
        results = summary()
        evidence("summary",results)
        verdict("gap" if results["flags"] else "diagnostic")
