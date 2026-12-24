"""Separate changes under refinement from signed differences between update rules."""
from itertools import product
import numpy as np
from rip_queue.parallel_reductions import parents
from rip_queue.science import evidence,verdict
from . import pulse as p
from . import shell as s

AXES = ("gas","law","direction","shape","level","courant")


def compare(entries):
    if set(entries)!=set(product(s.GAS,s.LAWS,p.DIRECTIONS,p.SHAPES,p.LEVELS,p.DT)):
        raise ValueError("missing pulse")
    comparisons = {}
    flags = []
    for gas,direction,shape in product(s.GAS,p.DIRECTIONS,p.SHAPES):
        for star in s.anchors(gas,"0"):
            idx = star["index"]
            label = "/".join([gas,str(idx),direction,shape])
            def get(law,level="800",dt="0.325"):
                return entries[gas,law,direction,shape,level,dt][idx]
            def values(law):
                return np.array(get(law)["observed"])
            checks = {}
            spread = {}
            for law in s.LAWS:
                fine = get(law)
                rows = [get(law,x,t) for x,t in product(p.LEVELS,p.DT)]
                mid = get(law,"400")
                dt = get(law,"800","0.65")
                spread[law] = (abs(values(law)-np.array(mid["observed"]))+
                               abs(values(law)-np.array(dt["observed"])))
                resid = max(abs(r[k]) for k in ("energy_drift","cut_residual","momentum_residual")
                            for r in rows)
                order = [p.diff(get(law,"200"),mid),p.diff(mid,fine)]
                tests = dict(ledger=resid<1e-7,reverse=max(r["reverse"] for r in rows)<1e-6,
                    initial_front=fine["early"]<.001,spatial=order[1]<.1 and order[1]<order[0],
                    temporal=p.diff(dt,fine)<.025)
                if not all(tests.values()):
                    flags.append([label,law,[k for k,v in tests.items() if not v]])
                checks[law] = dict(tests=tests,ledger=resid,reverse=fine["reverse"],partial=fine["partial"],
                    peak_transfer=fine["transfer"],net_transfer=fine["net"],
                    early=[get(law,l)["early"] for l in p.LEVELS],observed_peak=fine["observed_peak"],
                    light=fine["light"],acoustic=fine["acoustic"],scale=fine["scale"],
                    delay=fine["delay"],seconds=fine["unit_seconds"],speed=fine["max_speed"],
                    spatial=order,temporal=p.diff(dt,fine),path_effect=p.diff(fine,
                        {"observed":fine["endpoints"]}),endpoints_only=p.diff({"observed":fine["endpoints"]},fine))
            contrasts = {}
            for law in s.LAWS[1:]:
                d = values(law)-values("boost")
                # Choose the peak in the reference rather than the largest discrepancy.
                i = int(np.argmax(abs(values("boost"))))
                span = spread[law]+spread["boost"]
                clean = all(all(checks[k]["tests"].values()) for k in (law,"boost"))
                contrasts[law] = dict(time=float(p.SAMPLES[i]),ref=float(values("boost")[i]),index=i,
                    difference=float(d[i]),change=float(span[i]),relative=p.diff(get(law),get("boost")),
                    signed_resolved=bool(clean and abs(d[i])>3*span[i]),
                    path_difference=float(get(law)["path"][i]-get("boost")["path"][i]),
                    end_difference=float(get(law)["endpoints"][i]-get("boost")["endpoints"][i]))
            comparisons[label] = dict(checks=checks,contrasts=contrasts,rising=star["rising"])
    flat = [c for r in comparisons.values() for c in r["checks"].values()]
    summary = dict(tests=len(flat),flagged=len(flags),max_ledger=max(r["ledger"] for r in flat),
        max_reversal=max(r["reverse"] for r in flat),min_partial=min(r["partial"] for r in flat),
        max_early=max(r["early"][-1] for r in flat),max_sound=max(r["speed"] for r in flat),
        resolved={law:sum(r["contrasts"][law]["signed_resolved"] for r in comparisons.values())
                  for law in s.LAWS[1:]})
    example = {law:getrow[0] for (gas,law,direction,shape,n,t),getrow in entries.items()
               if (gas,direction,shape,n,t)==("rep1","out","single","800","0.325")}
    return dict(flags=flags,rows=comparisons,statistics=summary,example=example,
                emission_grid=p.SAMPLES.tolist())


def main():
    packets,hashes = parents("shell-signal")
    entries = {}
    for params,files in packets:
        r = files["reading.json"]
        if r["parameters"]!=params or r["inputs"]!=s.hashes():
            raise ValueError("changed pulse parameters")
        key = tuple(params[k] for k in AXES)
        if key in entries or [row["index"] for row in r["rows"]]!=[v["index"] for v in s.anchors(key[0],"0")]:
            raise ValueError("missing star or duplicate")
        entries[key] = r["rows"]
    evidence("summary",dict(inputs=hashes,archive=s.hashes(),**compare(entries)))
    verdict("diagnostic")


if __name__=="__main__":
    main()
