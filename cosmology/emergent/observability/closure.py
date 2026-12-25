"""Compare the active field ledger with the kinetic estimate in identical energy units."""
import json
import sys
import unittest
from rip_queue.data import sha
from rip_queue.science import evidence,verdict
from synthesis.consolidation.shear.summarize import collect
from . import energy as e

RECIPE="observability-closure-run"
AREA=e.AREA


def summarize(v,tag="fixed"):
    if "lost" in v or tag not in v["energy"]:
        return None
    d=v["energy"][tag]
    gain=d["dK"]
    total=d["global_residual"][0]
    local={}
    for cut,budget in d["regions"].items():
        signed=[u[0] for u in budget["residual"]]
        local[cut]=dict(signed=signed,largest=max(map(abs,signed)),absolute_sum=sum(map(abs,signed)))
    maximum=max([abs(total)]+[p["largest"] for p in local.values()])
    return dict(gain=gain,per_mass=d["dK_per_reduced"],total=total,level=d["level"],
        no_wrap=v["wrap_excluded"],local=local,maximum=maximum,below_gain=maximum<abs(gain),
        ratio=maximum/abs(gain) if gain else None,speed=d["relative"],times=d["times"])


def changes(panel):
    for index,name in ((4,"mesh"),(5,"cadence")):
        groups={}
        for k,v in panel.items():
            if v is not None:
                fields=k.split("_")
                n=int(fields.pop(index))
                groups.setdefault(tuple(fields),[]).append((n,k))
        for keys in groups.values():
            order=sorted(keys)
            for (_,prev),(_,now) in zip(order,order[1:]):
                a,b=panel[prev],panel[now]
                b[name]=dict(other=prev,gain=b["gain"]-a["gain"],total=b["total"]-a["total"],
                      same_sign=bool(a["gain"]*b["gain"]>0))


def score(rows,flags):
    old=e.archive("flux")
    panels={}
    for tag in ("fixed","half"):
        panel={k:summarize(v,tag) for k,v in old.items() if k.startswith("AB_light_")}
        for k,v in rows.items():
            assert k not in old
            u=summarize(v,tag)
            panel[k]=u
            if u is None:
                flags.append(k+" "+tag+" missing crossing")
            elif not u["below_gain"]:
                flags.append(k+" "+tag+" residual")
        changes(panel)
        panels[tag]=panel
    return panels


def errors(k,v):
    if "lost" in v:
        return [k+" "+v["lost"]]
    result=[]
    if v["loss"]>1e-7 or v["fractional"]>.01 or v["status"]!="return":
        result.append(k+" charge, energy or stop")
    if v["probe"]!="tracked" or any(v["geometry"].get(m+"_"+w) is None
            for m in ("clock","far_b") for w in ("16","32")):
        result.append(k+" probe")
    if k.split("_")[2]=="1792" and not v["wrap_excluded"]:
        result.append(k+" wrap")
    return result


if __name__=="__main__":
    path=AREA.parents[2]/"rip_queue"/"recipes"/(RECIPE+".json")
    grid=dict(part=json.loads(path.read_bytes())["parameters"]["part"]["choices"])
    sources={**{k:sha(AREA/k) for k in ("closure.py","closure.md","test_closure.py","energy.py",
        "../turn_interventions.json","../turn_flux.py","../turn_flux_results.json","../reference_array.py",
        "../ring_escape.py","../turn_reverse.py","../turn_pairs.py","../scale_release.py","../field_fall.py",
        "../second_scale.py","../passage.py","../carrier.py")},"recipe":sha(path)}
    if len(sys.argv)>1:
        key=sys.argv[1]
        try:
            row=e.flux.trial(key)
            json.dumps(row,allow_nan=False)
        except (ValueError,ArithmeticError) as err:
            row=dict(lost=str(err))
        evidence("reading",dict(parameters=dict(part=key),sources=sources,row=row))
        u=summarize(row)
        verdict("gap" if errors(key,row) or u is None or not u["below_gain"] else "diagnostic")
    else:
        jobs,inputs=collect(RECIPE,grid,lambda v:v["sources"]==sources)
        rows={k:jobs[k,]["row"] for k in grid["part"]}
        flags=[f for k,v in rows.items() for f in errors(k,v)]
        panels=score(rows,flags)
        tests=unittest.TextTestRunner(verbosity=2).run(unittest.defaultTestLoader.loadTestsFromNames(
            [__package__+".test_"+k for k in ("closure","energy")]+
            ["cosmology.emergent.test_"+k for k in ("turn_reverse","turn_flux","clock_forecast")]))
        if not tests.wasSuccessful():
            flags.append("tests")
        evidence("summary",dict(sources=sources,inputs=inputs,tests=tests.testsRun,flags=flags,
            failures=[str(v[0]) for v in tests.failures+tests.errors],rows=rows,panels=panels))
        verdict("gap" if flags else "diagnostic")
