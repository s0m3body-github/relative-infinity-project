"""Use identical station identities and send dates across compositions, grids and probe weights."""
from collections import Counter
import numpy as np
from rip_queue.parallel_reductions import parents
from rip_queue.science import evidence, verdict


def compare(src):
    rows = src["rows"]
    valid = {k:v for k,v in rows.items() if "lost" not in v}
    status = Counter(x["status"] for v in valid.values() for x in v["stations"])
    out = {}
    groups = sorted({k.rsplit("_",3)[0] for k in rows})
    for case in groups:
        for i,s in enumerate(("0","144","288","432","576")):
            if i==0:
                continue
            def site(j,a,w,n):
                return valid[f"{case}_{a}_{w}_{n}"]["stations"][j]
            def intersection(weights,grids):
                names = [(a,w,n) for a in ("A","B","C") for w in weights for n in grids]
                if not all(f"{case}_{a}_{w}_{n}" in valid for a,w,n in names):
                    return dict(incomplete=True)
                bad = [f"{a}_{w}_{n}" for a,w,n in names if valid[f"{case}_{a}_{w}_{n}"]["invalid"]]
                good,far = [],[]
                for j in range(8):
                    sites = [site(j,*p) for p in names]
                    if any("mean" not in q["growth"][s] for q in sites):
                        continue
                    good.append(j)
                    if min(q["readings"][i]["clearance"] for q in sites)>=12:
                        far.append(j)
                result = dict(valid=good,far=far,bad=bad)
                if not far:
                    return result
                def collect(channel):
                    return np.array([[[[site(j,a,w,n)["growth"][s][channel] for j in far]
                        for a in ("A","B","C")] for w in weights] for n in grids])
                g = collect("mean")
                finest = g[-1,0]
                b = np.array([site(j,"A",0,32)["fixed"]["b"][i] for j in far])
                m = np.array([site(j,"A",0,32)["fixed"]["mass"][i] for j in far])
                result.update(interval=[float(finest.min()),float(finest.max())],
                    median=float(np.median(finest)),b=[float(min(b)),float(max(b))],
                    mass=[float(min(m)),float(max(m))],max_b_difference=float(np.max(abs(finest-b))),
                    max_mass_difference=float(np.max(abs(finest-m))),
                    composition=float(np.ptp(finest,axis=0).max()),
                    sites=float(np.ptp(finest,axis=1).max()),
                    split=float(np.max(abs(collect("split")[-1,0]))),
                    mesh=float(np.max(abs(g[-2,0]-finest))) if len(grids)>1 else None,
                    weights={str(w):float(np.max(abs(g[-1,k]-finest))) for k,w in enumerate(weights)})
                return result
            out[case+"_"+s] = dict(passive=intersection([0],[8,16,32]),
                full=intersection([0,1,10],[8,16,32]),fine=intersection([0],[32]))
    return dict(panels=out,station_status=dict(status),inherited=src["flags"],tests=src["tests"])


if __name__=="__main__":
    packets,hashes = parents("recurring-cosmos-reference-array-score")
    assert len(packets)==1
    result = compare(packets[0][1]["summary.json"])
    evidence("summary",dict(inputs=hashes,**result))
    verdict("gap" if result["inherited"] else "diagnostic")
