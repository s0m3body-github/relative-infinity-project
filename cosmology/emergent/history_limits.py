"""Read the same time intervals on each mesh before comparing discrepancies."""
import json
import sys
import unittest
from pathlib import Path
import numpy as np
from rip_queue.data import sha
from rip_queue.parallel_reductions import parents
from rip_queue.science import evidence, verdict
from . import scheduled, joint_history as j

NAME = "recurring-cosmos-joint-stretch"
RECIPE = scheduled.ROOT / "rip_queue" / "recipes" / (NAME+"-run.json")
REVISION = "52a46cb3f9e96d3d165f172a53b952f3bf4a1fd7"


def rms(x):
    return float(np.mean(np.square(x))**.5)


def peak(x):
    k = int(np.argmax(abs(x)))
    return [float(x[k]),k]


def refinement(values,model=None):
    prev,last = values[-2:]
    out = dict(peak=peak(last),rms=rms(last),step_rms=rms(last-prev),
               step_max=peak(last-prev),fine14=float(last[14]) if len(last)>14 else None)
    if model is not None:
        out.update(model_rms=rms(last-model),predicted_peak=peak(model),
                   predicted14=float(model[14]) if len(last)>14 else None)
    if len(values)==3:
        low = values[0]
        older,estimate = (4*prev-low)/3,(4*last-prev)/3
        out.update(order_ratio=rms(prev-low)/out["step_rms"] if out["step_rms"] else None,
                   limit_peak=peak(estimate),limit_rms=rms(estimate),
                   coarse_limit_gap=rms(estimate-older),coarse_limit_max=peak(estimate-older))
        if model is not None:
            out.update(limit_model_rms=rms(estimate-model))
        if len(last)>14:
            out.update(limit14=float(estimate[14]),older14=float(older[14]))
    return out


def evaluate(rows):
    groups = {}
    for key in rows:
        a,s,n = key.split("_")
        groups.setdefault((int(a),int(s)),{})[int(n)] = rows[key]
    out = {}
    for (a,s),levels in sorted(groups.items()):
        meshes = sorted(levels)
        high = meshes[-1]
        pair = [levels[n] for n in meshes]
        latest = pair[-1]
        block = dict(grids=meshes,own=[r["ppm"] for r in pair],cycle=[r["cycle"] for r in pair],
                     sample=latest["sample"],mapped_sample=latest["mapped_sample"],
                     own_change=abs(latest["ppm"]-pair[-2]["ppm"]))
        for field in ("mapped","quarter"):
            x = [np.asarray(r[field]) for r in pair]
            local = np.asarray(latest["local"]) if field=="mapped" else None
            diag = refinement(x,local)
            if a==s:
                base = np.asarray(groups[(1,1)][high][field])
                diag.update(scaled_error=rms(x[-1]-base/s**2),
                            scaled_rms=rms(x[-1])*s**2)
                if (a//2,s//2) in groups:
                    old = np.asarray(groups[(a//2,s//2)][high][field])
                    diag.update(halving=rms(old)/rms(x[-1]),previous_error=rms(x[-1]-old/4))
            block[field] = diag
        if latest["matched"] is not None:
            signal = {}
            for k in ("line","interval","growth","curvature"):
                v = float(latest["matched"][k])
                signal[k] = dict(fraction=v,percent=100*v,step_percent=100*abs(v-pair[-2]["matched"][k]))
            block["matched"] = signal
        out[f"{a}_{s}"] = block
    return out


def records(mode):
    source = NAME+("-run" if mode=="interim" else "-score")
    wanted = set(json.loads(RECIPE.read_bytes())["parameters"]["part"]["choices"])
    packets,hashes = parents(source)
    for path in Path("/parents").glob("*.json"):
        if json.loads(path.read_bytes())["run"]["revision"]!=REVISION:
            raise ValueError("unexpected parent revision")
    if mode=="interim":
        wanted.remove("32_32_96")
        rows = {}
        for params,files in packets:
            value = files["reading.json"]
            if value["parameters"]!=params or value["sources"]["study_recipe"]!=sha(RECIPE):
                raise ValueError("invalid input")
            if value["sources"]["joint_history.py"]!=sha(scheduled.AREA/"joint_history.py"):
                raise ValueError("source changed")
            rows[params["part"]] = value["row"]
        flags = []
        if set(rows)!=wanted or any("lost" in v for v in rows.values()):
            raise ValueError("unexpected partial grid")
        j.reduce(rows,flags)
    elif mode=="full":
        packet = packets[0][1]["summary.json"]
        if len(packets)!=1 or packet["sources"]["study_recipe"]!=sha(RECIPE):
            raise ValueError("unexpected summary")
        flags,rows = packet["flags"],packet["rows"]
    else:
        raise ValueError(mode)
    if set(rows)!=wanted:
        raise ValueError("incomplete grid")
    return rows,flags,hashes


if __name__=="__main__":
    mode = sys.argv[1]
    rows,flags,hashes = records(mode)
    suite = unittest.defaultTestLoader.loadTestsFromNames(
        [__package__+".test_history_limits",__package__+".test_joint_history"])
    tests = unittest.TextTestRunner(verbosity=2).run(suite)
    if not tests.wasSuccessful():
        flags.append("tests")
    evidence("summary",dict(mode=mode,tests=tests.testsRun,flags=flags,inputs=hashes,
             sources={k:sha(scheduled.AREA/k) for k in ("history_limits.py","history_limits.md",
             "test_history_limits.py","joint_history.py")},profiles=len(rows),
             groups=evaluate(rows) if all("lost" not in x for x in rows.values()) else {}))
    verdict("gap" if flags else "diagnostic")
