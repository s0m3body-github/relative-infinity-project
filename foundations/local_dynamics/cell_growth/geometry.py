"""Preserve multiple distances, finite windows and the known-dimension controls."""
from itertools import product
import math
from statistics import median
from rip_queue.parallel_reductions import parents
from rip_queue.science import evidence,verdict
from .mesh import SHAPES,SCALES,BLOCKS


def summary(samples):
    def span(vals):
        x=[v for v in vals if v is not None]
        return dict(n=len(x),median=median(x),range=[min(x),max(x)]) if x else dict(n=0)
    def slope(a,b):
        if b["radius"]<=a["radius"]:
            return None
        return math.log(b["n"]/a["n"])/math.log(b["radius"]/a["radius"])
    def scale(size):
        runs=[samples[size,b] for b in BLOCKS]
        def describe(get):
            return span([get(r) for r in runs])
        def profile(name):
            return {k:describe(lambda r:r["baseline"][name][k]) for k in runs[0]["baseline"][name]}
        return dict(n=runs[0]["n"],radius=describe(lambda r:r["baseline"]["radius"]),
            max_balance_error=max(max(r["baseline"]["gauss_error"],r["baseline"]["mass_error"]) for r in runs),
            mean_degree=describe(lambda r:r["baseline"]["mean_degree"]),
            volume=profile("volume"),spectral=profile("spectral"),flux_exponent=profile("flux_exponent"),
            active_bonds=describe(lambda r:r["added"]),
            shortcut={kind:dict(hops_before=span([h for r in runs for h in r["contacts"][kind]["initial_hops"]]),
               radius_ratio=describe(lambda r:r["contacts"][kind]["ordinary"]["radius"]/r["baseline"]["radius"]),
               spectral64=describe(lambda r:r["contacts"][kind]["ordinary"]["spectral"]["64"]))
               for kind in runs[0]["contacts"]})
    def rec(size,block):
        row=samples[size,block]
        return dict(n=row["n"],radius=row["baseline"]["radius"])
    fit=[span([slope(rec(a,b),rec(z,b)) for b in BLOCKS]) for a,z in zip(SCALES,SCALES[1:])]
    rows={str(s):scale(s) for s in SCALES}
    # A finite screening rule, no likelihood or fit. Do not select only good windows.
    tests=fit+[rows[str(n)][key][w] for n in SCALES[-2:]
               for key,w in (("spectral","32"),("spectral","64"),("volume","4"))]
    near=all(t["n"]==len(BLOCKS) and 2.5<=t["median"]<=3.5 for t in tests)
    return dict(scales=rows,radius_dimensions=fit,near_three=near)


def main():
    packets,hashes=parents("cells-graph")
    rows={}
    for params,files in packets:
        r=files["sample.json"]
        if any(r[k]!=v for k,v in params.items()):
            raise ValueError("input drift")
        rows[r["shape"],int(r["size"]),r["block"]]=r
    if set(rows)!=set(product(SHAPES,SCALES,BLOCKS)):
        raise ValueError("incomplete geometry")
    output={k:summary({(s,b):rows[k,s,b] for s,b in product(SCALES,BLOCKS)}) for k in SHAPES}
    passed=[k for k,d in output.items() if d["near_three"]]
    eligible=output["grid3"]["near_three"] and not any(output[k]["near_three"] for k in ("grid2","grid4"))
    evidence("geometry",dict(inputs=hashes,shapes=output,near_three=passed,
                  controls_resolved=eligible,interpretable=[k for k in passed if not k.startswith("grid")] if eligible else None))
    verdict("diagnostic")

if __name__=="__main__":
    main()
