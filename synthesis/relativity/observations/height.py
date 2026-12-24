"""Matched J1537 forecasts with the earlier J1757 Solar height sensitivity."""
import sys
import numpy as np
from rip_queue.science import evidence,verdict
from . import tails, j1537 as j, galactic as g


def panel(name,scheme):
    model=g.model(name)
    lon,lat=g.direction()
    table=j.catalog()
    ref=table["fields"][name]
    def pair(d,L=80):
        return g.shift(model,d,lon,lat,g.P,L,h=.0208)
    np.testing.assert_allclose(pair(.94),ref["at_094_height"],rtol=0.,atol=1.e-8)
    ds=np.array(table["kpc"])
    fine=np.array([pair(d) for d in ds])
    coarse=np.array([pair(d,48) for d in ds])
    mid=np.array([pair(d) for d in (ds[1:]+ds[:-1])/2])
    sample=tails.packet(0,scheme,extra_fields={"raised":fine.sum(axis=1),"replay":ref["projection"]})
    rows=sample["rows"]
    matched={}
    for law in ("alternate","reference"):
        for anchor in j.ANCHORS:
            key=f"{law}/{anchor}"
            plane=rows[f"{key}/{name}"]
            assert plane==rows[f"{key}/replay"]
            raised=rows[f"{key}/raised"]
            matched[key]=dict(plane=plane,raised=raised,flip=plane["includes"]!=raised["includes"])
    return dict(model=name,scheme=scheme,n=sample["n"],counts=sample["counts"],matched=matched,
                projection=fine.sum(axis=1).tolist(),refinement=float(abs(fine-coarse).max()),
                midpoint=float(abs(mid-(fine[1:]+fine[:-1])/2).max()))


def reduce(packets):
    todo={(m,s) for m in g.MODELS for s in tails.SCHEMES}
    grid={}
    for p,f in packets:
        a=f["height.json"]
        key=p["model"],p["scheme"]
        if key not in todo or key!=(a["model"],a["scheme"]) or a["n"]!=tails.N or len(a["matched"])!=4:
            raise ValueError("unexpected height comparison")
        todo.remove(key)
        grid[key]=a
    if todo:raise ValueError("incomplete height study")
    results={}
    for m in g.MODELS:
        for s in tails.SCHEMES:
            row=grid[m,s]
            if row["counts"]!=grid[g.MODELS[0],s]["counts"]:raise ValueError("changed samples")
            np.testing.assert_allclose(row["projection"],grid[m,"paired"]["projection"],atol=1.e-8,rtol=0.)
            results[f"{m}/{s}"]=row
    flips={k:[tag for tag,v in a["matched"].items() if v["flip"]] for k,a in results.items()}
    return dict(height_pc=20.8,probabilities=tails.PROBS,flips=flips,results=results)


if __name__=="__main__":
    if sys.argv[1]=="reduce":
        from rip_queue.parallel_reductions import parents
        packets,hashes=parents("j1537-height")
        evidence("readings",dict(reduce(packets),inputs=hashes))
    else:
        evidence("height",panel(sys.argv[1],sys.argv[2]))
    verdict("diagnostic")
