"""Combine intensity paths in pixel space, preserving their original thermal preparations."""
import json
from itertools import product
from pathlib import Path
import sys
import numpy as np

import rip_queue
from rip_queue.parallel_reductions import parents
from rip_queue.science import evidence, verdict
from . import paths
from ... import reduce
from .... import study as s

ROOT=Path(__file__).parent


def reflect(pack):
    # Express reverse winding in the positive travel convention. Save the
    # actual lab sign as well. Left and right pixel shifts exchange roles.
    data=pack["data"]
    result=dict(data)
    for k in ("normal","broad","left","right"):
        other={"left":"right","right":"left"}.get(k,k)
        result[k]=np.asarray(data[other])[:,::-1].tolist()
    for k in ("first","action"):
        result[k]=(-np.asarray(data[k])).tolist()
    return dict(pack,data=result)

def mix_modes(d,panel,law,first,last,chunks,cfg):
    """Use exactly the occupations at preparation, before either depth step."""
    groups=[]
    averages={p:[] for p in s.PREPS}
    flat=[]
    for twist,items in chunks.items():
        flat+=items
        if any(r["twist"]!=twist or r["drive"]!=d or r["level"]!=panel or
               r["source"]!=first or r["finish"]!=last or r["phase"]!=s.samples(d) or
               r["end_depth"]!=cfg["l"]*(1+int(last)/100.) for r in items):
            raise ValueError("branch labels or endpoints")
        groups.append(s.unpack(d,panel,law,items,expected_config=cfg))
        work=np.concatenate([v["work"] for v in items])
        if not np.isfinite(work).all():
            raise ValueError("invalid optical work")
        for p,(temp,pops) in s.PREPS.items():
            w=np.mean([s.occupation(np.asarray(items[0]["E"]),n,temp,len(work),
                       items[0]["info"]["dimension"])[0] for n in pops],axis=0)
            averages[p].append(float((w@work)/w.sum()))
    start_depth=cfg["l"]*(1+int(first)/100.)
    reduce.check_exposure(flat,panel,start_depth)
    if len({r["reference"] for r in flat})!=1:
        raise ValueError("mixed energy origins")
    pixels={}
    for p in s.PREPS:
        pack=dict(weight=float(np.mean([g[p]["weight"] for g in groups])),
                  tail=max(g[p]["tail"] for g in groups),
                  data={k:np.mean([g[p]["data"][k] for g in groups],axis=0).tolist()
                        for k in groups[0][p]["data"]})
        pixels[p]=reflect(pack) if panel=="mirror" else pack
    return dict(pixels=pixels,work={p:float(np.mean(v)) for p,v in averages.items()},
                steps=flat[0]["steps"],reference=flat[0]["reference"],
                max_error=max(r["error"] for r in flat),
                max_residual=max(r["info"]["residual"] for r in flat))


def aggregate(panel,packets,*,test_grid=None):
    name="order-"+panel
    axes=("drive","start","mode","twist","block")
    grid=json.loads((Path(rip_queue.__file__).parent/"studies"/
                     (name+".json")).read_text())["stages"][0]["grid"]
    if test_grid is not None:
        grid=test_grid
    row={}
    for params,files in packets:
        v=files["exposure.json"]
        key=tuple(params[k] for k in axes)
        if (key in row or v["panel"]!=panel or v["pilot"] or
                any(v[k]!=value for k,value in params.items())):
            raise ValueError("wrong or duplicated sector")
        row[key]=v
    if set(row)!=set(product(*(grid[k] for k in axes))):
        raise ValueError("missing sector")
    result={}
    for d,first,mode in product(*(grid[k] for k in axes[:3])):
        q,ref,grids,clock,native=paths.grids(panel,d,int(first),grid["twist"][0])
        methods=(["local","wave"]+(["zero"] if d in ("5","15") else [])) if mode=="pair" else [mode]
        sectors={t:[row[d,first,mode,t,b] for b in grid["block"]] for t in grid["twist"]}
        for law in methods:
            g=grids[law][int(first)]
            reuse=(panel!="mirror" and (law=="wave" or
                   (law=="local" and clock[law]==native and g.offset==ref.offset)))
            ends=[i for i in grid["start"] if not reuse or i!=first]
            for t,items in sectors.items():
                for v in items:
                    if (set(v["parts"])!=set(methods) or set(v["parts"][law])!=set(ends) or
                            v["steps"]!=clock or any(r["steps"]!=clock[law] or
                            r["reference"]!=g.offset for r in v["parts"][law].values())):
                        raise ValueError("protocol changed")
            for last in ends:
                chunks={t:[v["parts"][law][last] for v in items] for t,items in sectors.items()}
                out=result.setdefault(d,{}).setdefault(law,{})
                out[first+"/"+last]=mix_modes(d,panel,law,first,last,chunks,q)
    return result


if __name__=="__main__":
    panel=sys.argv[1]
    packets,hashes=parents("order-"+panel)
    evidence("summary",dict(inputs=hashes,panel=panel,rows=aggregate(panel,packets)))
    verdict("diagnostic")
