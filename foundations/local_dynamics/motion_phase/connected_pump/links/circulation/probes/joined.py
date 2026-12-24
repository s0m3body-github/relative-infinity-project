"""Verify pinned reductions and join controls across the resolution studies."""
from pathlib import Path
import json
import sys
import numpy as np
from rip_queue.data import sha
from rip_queue.parallel_reductions import verified_steps
from rip_queue.science import evidence, verdict
from . import compare, environment

ROOT = Path(__file__).parent
GROUPS = {"paths":("map-first","map-controls","map-transfer","map-space"),
          "waits":("return-fast","return-scan","return-phase","return-fine"),
          "reserved":("predict","predict-check","predict-phase")}


def load(group):
    manifest = json.loads((ROOT/"jobs.json").read_text())["studies"]
    index = {x["study"][8:]:x for x in manifest}
    out, hashes = {}, {}
    for key in GROUPS[group]:
        job = index[key]
        path = Path("/parents")/(job["score"]+".json")
        d = json.loads(path.read_bytes())
        r = d["run"]
        if (r["id"]!=job["score"] or r["revision"]!=job["revision"]
                or r["status"]!="completed" or r["recipe"]!=job["study"]+"-score"
                or not verified_steps(r,d["receipts"])):
            raise ValueError(f"unverified {key}")
        result = d["files"]["summary.json"]["data"]
        if len(result["inputs"])!=job["total"]-1 or set(result["inputs"])!=set(r["after"]):
            raise ValueError("unmatched grid")
        hashes[job["score"]] = sha(path)
        out[key] = result["rows"]
    return out, hashes


def paths(rows):
    merged = {}
    for scan in rows.values():
        for ms,levels in scan.items():
            for level,row in levels.items():
                target = merged.setdefault(ms,{}).setdefault(level,dict(maps={},pairs={}))
                target["maps"].update(row["maps"])
                target["pairs"].update(row["pairs"])
    output = {}
    for ms,levels in merged.items():
        out = {}
        for level,q in levels.items():
            pairs = q["pairs"]
            v = pairs["base"]
            z = dict(pre_map=q["maps"]["pre"],post_map=q["maps"]["post"],
                     pre_minus_post={m:v[m] for m in compare.METHODS},
                     endpoint_difference=v["endpoint_gap"])
            for key,sign in (("Shift",1),("Mirror",-1),("Back",1),("Long",1)):
                if key not in pairs:
                    continue
                other = pairs[key]
                if key in ("Shift","Mirror"):
                    z[key] = {m:{k:other[m]["20"][k]-
                        (1 if k.startswith("band") else sign)*v[m]["20"][k]
                        for k in compare.KEYS} for m in compare.METHODS}
                else:
                    z[key] = {m:other[m]["20"] for m in compare.METHODS}
            out[level] = z
        out["signs"] = {m:{k:{l:np.sign(v["pairs"]["base"][m]["20"][k]).item()
                              for l,v in levels.items()} for k in compare.KEYS}
                        for m in compare.METHODS}
        output[ms] = out
    return output


def forecasts(rows,group):
    out = {}
    lag = {}
    phase = rows["return-phase" if group=="waits" else "predict-phase"]
    primary = "middle" if group=="waits" else "nominal"
    for name,scan in rows.items():
        if name.endswith("-phase"):
            continue
        for drive,levels in scan.items():
            for level,pauses in levels.items():
                for w,row in pauses.items():
                    report = {}
                    for m in compare.METHODS:
                        q = row[m]
                        y = q["signals"]
                        mu = y["phase_mean"]
                        d = dict(bare=y["bare"],store=y["store"],phase4=mu,
                                 work_error=q["energy_bound"],impulse_error=q["impulse_bound"])
                        if level==primary:
                            interlace = phase[drive][level][w][m]
                            mu = (mu+interlace["signals"]["phase_mean"])/2
                            d.update(phase8=mu,phase_change=mu-y["phase_mean"])
                        d["store_minus_phase"] = y["store"]-mu
                        if group=="reserved":
                            d["scores"] = {k:environment.measured(drive,u)
                                for k,u in (("bare",y["bare"]),("store",y["store"]),("phase",mu))}
                        else:
                            d.update(flip_minus_store=q["flip_minus_store"],
                                     return_contrast=q["return_contrast"],
                                     net_return=q["balance"]["first_return"],
                                     quarter_difference=q.get("quarter_difference"))
                        report[m] = d
                    report["contact_minus_wave"] = {k:report["local"][k]-report["wave"][k]
                        for k in ("store","bare","phase4","store_minus_phase")}
                    out.setdefault(drive,{}).setdefault(level,{})[w] = report
                    if group=="reserved":
                        for m in compare.METHODS:
                            for law,sc in report[m]["scores"].items():
                                if not sc["within_two"]:
                                    lag.setdefault(level,{}).setdefault(m,{}).setdefault(law,[]).append(drive)
    return dict(rows=out,misses=lag)


if __name__=="__main__":
    group = sys.argv[1]
    rows,hashes = load(group)
    result = dict(rows=paths(rows)) if group=="paths" else forecasts(rows,group)
    evidence("summary",dict(result,inputs=hashes))
    verdict("diagnostic")
