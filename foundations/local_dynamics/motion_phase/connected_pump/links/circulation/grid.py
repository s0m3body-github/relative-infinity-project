"""Resolve uniformly occupied momenta with independent shifts of the quadrature."""
import numpy as np
from rip_queue.parallel_reductions import parents
from ... import pump, trials
from .. import protocol

TARGETS=("pass30","turn30")
CONTROLS=tuple(k for k in protocol.PATHS if k not in TARGETS)
nodes=pump.phases


def spread(positions):
    N=len(positions)
    if N<12 or N%12 or (N//12)&(N//12-1):
        raise ValueError("the grid must double from 12")
    n=12
    ref=positions.mean(axis=0)
    out={}
    while n<=N:
        groups=positions.reshape(n,N//n,-1).mean(axis=0)
        fits=np.array([trials.fitted(row) for row in groups])
        out[str(n)]=dict(low=float(fits.min()),high=float(fits.max()),
                  max_shift=float(np.max(np.abs(fits-trials.fitted(ref)))),
                  per_cycle=np.max(abs(groups-ref),axis=0).tolist())
        n*=2
    return out


def summarize(path,data):
    tag,_,count=protocol.setting(path)
    pos=data["position"]
    if pos.shape[1]!=count or not all(q.shape==pos.shape and np.isfinite(q).all()
                                      for q in data.values()):
        raise ValueError("lost observations")
    means={k:v.mean(axis=0) for k,v in data.items()}
    row=protocol.observe(means.pop("position"),tag)
    row["by_cycle"]={k:v.tolist() for k,v in means.items()}
    row["sampling"]=spread(pos)
    row["sector_range"]=[float(pos[:,-1].min()),float(pos[:,-1].max())]
    row["fits"]={k:trials.fitted(v) for k,v in means.items()
                 if k in ("dephase","reset","intensity","positive","negative","temporal")}
    return row


def packet(path,setting,part,parts,width,calculate):
    if not 0<=part<parts:
        raise ValueError("shard")
    k=nodes(parts*width)[part::parts]
    raw=calculate(k)
    limits={key:float(v) for key,v in raw.items() if np.isscalar(v)}
    data={key:v.tolist() for key,v in raw.items() if key not in limits}
    return dict(path=path,setting=setting,part=part,parts=parts,width=width,
                nodes=k.tolist(),limits=limits,data=data)


def collect(recipe,paths,settings,parts,width,*,analyze=summarize):
    packets,hashes=parents(recipe)
    groups={}
    for params,files in packets:
        row=files["sector.json"]
        key=(params["path"],params["setting"])
        part=int(params["part"])
        group=groups.setdefault(key,{})
        if (row["path"],row["setting"],row["part"],row["parts"],row["width"])!=(
                *key,part,parts,width) or part in group:
            raise ValueError("shard mismatch")
        np.testing.assert_allclose(row["nodes"],nodes(parts*width)[part::parts],rtol=0.,atol=2e-15)
        group[part]=row
    if set(groups)!={(p,s) for p in paths for s in settings}:
        raise ValueError("missing settings")
    results={}
    for (path,setting),group in sorted(groups.items()):
        if set(group)!=set(range(parts)):
            raise ValueError("incomplete momentum grid")
        rows=[group[i] for i in range(parts)]
        if any(set(q[k])!=set(rows[0][k]) for q in rows for k in ("data","limits")):
            raise ValueError("inconsistent evidence")
        data={k:np.stack([r["data"][k] for r in rows],axis=1).reshape(parts*width,-1)
              for k in rows[0]["data"]}
        record=analyze(path,data)
        record["limits"]={k:max(r["limits"][k] for r in rows) for k in rows[0]["limits"]}
        results.setdefault(path,{})[setting]=record
    return dict(rows=results,inputs=hashes,momenta=parts*width)
