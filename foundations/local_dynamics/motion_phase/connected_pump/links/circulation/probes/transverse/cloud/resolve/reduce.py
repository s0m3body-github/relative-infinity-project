"""Check the frozen grid, pool state diagnostics and compare sensor fits to the same observations."""
from itertools import product
import json
import math
from pathlib import Path
import sys
import numpy as np
import rip_queue
from rip_queue.parallel_reductions import parents
from rip_queue.science import evidence, verdict
from . import paired, imaging
from .. import study as s


def extras(items,group):
    # Weights are determined by the trapped initial spectrum, prior to motion.
    if not items[0]["extra"]:
        return {}
    base=items[0]["parts"]["wave"]
    if any(v["phase"]!=items[0]["phase"] for v in items):
        raise ValueError("state comparison clocks")
    E=np.array(base["E"])
    stop=s.divide(E,s.WIDTH)[-1][-1]
    T,pops=s.PREPS["equal"]
    w=np.mean([s.occupation(E,n,T,stop,base["info"]["dimension"])[0] for n in pops],axis=0)
    if abs(w.sum()-group["equal"]["weight"])>1.e-8:
        raise ArithmeticError("weight")
    return {k:np.concatenate([v["extra"][k] for v in items],axis=1)@w for k in items[0]["extra"]}


def check_exposure(parts,level,expected):
    # Only the rescaled input involves a numerical eigenvector on each node.
    # Keep the exact exposure times, step counts and all literal depths.
    limit=32*math.ulp(expected) if level=="rescaled" else 0.
    depths=[v["depth"] for v in parts]
    if (not math.isfinite(expected) or
            any(not math.isfinite(v) or abs(v-expected)>limit for v in depths) or
            max(depths)-min(depths)>limit or
            any(v["phase"]!=parts[0]["phase"] or v["steps"]!=parts[0]["steps"] for v in parts)):
        raise ValueError("unmatched exposure")
    return [min(depths),max(depths)]


def combine(d,l,mode,twists,items,*,save_pixels=False):
    q=paired.config(d,l)
    expected=s.build(q,0.,"projected").l if l=="rescaled" else q["l"]
    rows=[ [items[t,str(i)] for i in range(s.KEEP//s.WIDTH)] for t in twists ]
    ref=rows[0][0]
    if any(v["pilot"] or set(v["parts"])!=set(ref["parts"]) for row in rows for v in row):
        raise ValueError("partial dynamics")
    out={}
    for law in ref["parts"]:
        chunks=[[v["parts"][law] for v in row] for row in rows]
        groups=[s.unpack(d,l,law,chunk,expected_config=q) for chunk in chunks]
        flat=sum(chunks,[])
        observed=check_exposure(flat,l,expected)
        by={p:s.display(d,groups,p) for p in s.PREPS}
        record=dict(cases=by,phase=flat[0]["phase"],depth=flat[0]["depth"],
                    depth_range=observed,expected_depth=expected,
                    steps=flat[0]["steps"],max_error=max(v["error"] for v in flat),
                    max_residual=max(v["info"]["residual"] for v in flat))
        if save_pixels:
            record["pixels"]={p:dict(
                weight=float(np.mean([g[p]["weight"] for g in groups])),
                tail=max(g[p]["tail"] for g in groups),
                data={k:np.mean([g[p]["data"][k] for g in groups],axis=0).tolist()
                      for k in groups[0][p]["data"]}) for p in s.PREPS}
        if d in s.EXTRAS:
            record["profiles"]=imaging.details(d,groups,"equal",by["equal"])
        if law=="wave" and mode=="pair":
            tagged=[extras(row,g) for row,g in zip(rows,groups,strict=True)]
            total=sum(g["equal"]["weight"] for g in groups)
            history={k:(sum(t[k] for t in tagged)/total).tolist() for k in tagged[0]}
            record["history"]=dict(phase=ref["phase"],**history)
        out[law]=record
    if mode=="pair":
        if "zero" in out and out["zero"]["steps"]!=out["local"]["steps"]:
            raise ValueError("energy origin clock")
        for law,v in out.items():
            np.testing.assert_allclose(v["cases"]["equal"]["side"],
                np.array(out["wave"]["history"]["side_"+law])[[0,4,8]],rtol=0.,atol=2.e-8)
    return out


def score(name,*,save_pixels=False):
    packets,hashes=parents(name)
    grid=json.loads((Path(rip_queue.__file__).parent/"studies"/(name+".json")).read_text())["stages"][0]["grid"]
    fields=("drive","level","mode","twist","block")
    axes=[grid[k] for k in fields]
    rows={}
    for p,files in packets:
        v=files["propagation.json"]
        key=tuple(p[k] for k in fields)
        if key in rows or any(v[k]!=x for k,x in p.items()):
            raise ValueError("duplicate or mislabelled")
        rows[key]=v
    if set(rows)!=set(product(*axes)):
        raise ValueError("missing propagation")
    out={}
    for d,l,m in product(*axes[:3]):
        items={(t,j):rows[d,l,m,t,j] for t,j in product(*axes[3:])}
        data=combine(d,l,m,axes[3],items,save_pixels=save_pixels)
        dst=out.setdefault(l,{}).setdefault(d,{})
        if dst.keys() & data.keys():
            raise ValueError("duplicate law")
        dst.update(data)
    if any(not {"local","wave"}<=set(v) for level in out.values() for v in level.values()):
        raise ValueError("missing reference")
    return dict(rows=out,inputs=hashes)


if __name__=="__main__":
    paired.checks()
    evidence("summary",score(sys.argv[1]))
    verdict("diagnostic")
