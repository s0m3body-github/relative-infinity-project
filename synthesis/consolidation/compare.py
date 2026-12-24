"""Cross every simulated star only with the companion at the identical field coupling."""
import sys
from itertools import product
from rip_queue.parallel_reductions import parents
from rip_queue.science import evidence,verdict
from rip_queue.data import sha
from . import balance as b


def match(a,c):
    pair = dict(index=a["index"],resolved=False)
    if a["index"]!=c["index"] or not (a["resolved"] and c["resolved"]):
        return dict(pair,radial=a,fine=c)
    err = max(abs(a["inertia"]-c["inertia"]),abs(c["inertia"]-c["work"]),
              abs(c["moment_error"]),abs(c["virial_error"]))
    radius = abs(a["radius_m"]/c["radius_m"]-1)
    return dict(c,resolved=bool(err<2.e-8 and radius<2.e-6 and a["rising"]==c["rising"]),
                error=err,radius_disagreement=radius)


def compare(star,wd):
    if not (star["resolved"] and wd["resolved"]):
        return dict(resolved=False)
    x,y = star["inertia"],wd["inertia"]
    a,d = star["error"],wd["error"]
    low = 1.e6*((y-d)/(x+a)-1)
    high = 1.e6*((y+d)/(x-a)-1)
    value = b.fall(star,wd)
    cuts = {}
    for item in b.DATA["campaigns"]:
        cap = float(item["abs95_ppm"])
        center = float(item["signed_center_ppm"])
        cuts[item["campaign"]+"/"+item["model"]] = dict(
            ppm_minus_center=value-center,reference_minus_center=-center,cap=cap,
            status="outside" if low>cap or high<-cap else
            "inside" if low>=-cap and high<=cap else "straddles")
    return dict(resolved=True,ppm=value,numerical=[low,high],cuts=cuts,
                timing=all(v["status"]=="inside" for v in cuts.values()),
                rising=star["rising"] and wd["rising"],spin=star["spin_fraction"]<1,
                cold_optical=abs(wd["logg_z"])<=2,logg_z=wd["logg_z"])


def reduce(grid):
    groups = {}
    flags = []
    for kappa in b.KAPPA:
        previous = {"0":"once1","1":"tov"}.get(kappa)
        rows = {}
        for gas,off in product(b.MATERIALS,b.OFFSETS):
            radial,fine = (grid[kappa,gas,off,m] for m in b.METHODS)
            rows[gas,off] = [match(a,c) for a,c in zip(radial,fine,strict=True)]
            for star in rows[gas,off]:
                if not star["resolved"]:
                    flags.append([kappa,gas,off,star["index"]])
        sample = {}
        central = {}
        for gas,off,other in product(b.MATERIALS,b.OFFSETS,b.OFFSETS):
            if gas=="helium":
                continue
            for star,wd in product(rows[gas,off],rows["helium",other]):
                key = "/".join([gas,off,other,str(star["index"]),str(wd["index"])])
                result = compare(star,wd)
                sample[key] = result
                if off==other=="0" and star["index"]==wd["index"]==0:
                    heavy = b.DATA["reference"][previous][gas]["heavy_minus_2sigma"] if previous else None
                    basic = all(result.get(v,False) for v in ("resolved","rising","spin","timing"))
                    central[gas] = dict(result,heavy_margin_solar=heavy,conditional_timing=basic,
                        heavy_and_timing=basic and heavy>=0 if previous else None,
                        including_cold_optical=basic and heavy>=0 and result["cold_optical"] if previous else None)
        groups[kappa] = dict(reference=previous,central=central,pairs=sample,
                             profiles={"/".join(k):v for k,v in rows.items()})
    return dict(flags=flags,groups=groups,
                controls={law:{gas:v["heavy_minus_2sigma"] for gas,v in data.items() if gas in ("free","rep025")}
                          for law,data in b.DATA["reference"].items()})


def main():
    packets,hashes = parents("consolidation-balance")
    entries = {}
    for params,files in packets:
        r = files["profile.json"]
        if r["inputs"]!=sha(b.INPUT) or r["parameters"]!=params:
            raise ValueError("unmatched profiles")
        entries[tuple(params[k] for k in ("kappa","gas","offset","method"))] = r["stars"]
    if set(entries)!=set(product(b.KAPPA,b.MATERIALS,b.OFFSETS,b.METHODS)):
        raise ValueError("incomplete coupled comparison")
    evidence("comparison",dict(inputs=hashes,anchors=sha(b.INPUT),**reduce(entries)))
    verdict("diagnostic")


if __name__=="__main__":
    main()
