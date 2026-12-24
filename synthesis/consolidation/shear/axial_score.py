"""Cross the two radial meshes, the three resolutions and the two wave equations."""
from itertools import product
import numpy as np
from rip_queue.science import evidence,verdict
from .summarize import collect
from . import axial as w


def angle(a,b):
    return np.angle(np.exp(1j*(np.asarray(a)-np.asarray(b))))


def maximum(a):
    return float(np.max(np.abs(a)))


def compare():
    frozen = w.archive()
    rows,hashes = collect("shear-scatter",w.GRID,lambda r:r["inputs"]==frozen)
    grid = w.GRID
    flags,pairs,summary = [],{},{}
    for star,l in product(grid["star"],grid["ell"]):
        label = star+"/"+l
        runs = [rows[star,a,l,n] for a,n in product(grid["axis"],grid["cells"])]
        fine = runs[2::3]
        waves = [r["wave"] for r in runs]
        a,b = fine[0]["wave"],fine[1]["wave"]
        signed = [maximum(v["difference"]) for v in waves]
        spread = maximum(angle(a["phase"],b["phase"]))
        last = max(maximum(angle(waves[i]["phase"],waves[i-1]["phase"])) for i in (2,5))
        delay = max(maximum(np.subtract(z["delay"],z["reference_delay"])) for z in (a,b))
        ratio = max(v["delay_error"] for v in (a,b))
        det = max(r["det"] for r in waves)
        reversal = max(r["reverse"] for r in waves)
        test = dict(background=max(max(r["state"]["old_radius_error"],r["state"]["orbit_mass_error"])
                                   for r in runs)<5e-6,
                    reversal=reversal<1.e-10,transfer=det<1.e-8,independent=max(signed[2::3])<1.e-4,
                    mesh=spread<1.e-4,refine=last<.001,delay=delay<.02 and ratio<.02)
        rotation = {}
        if l=="2":
            spin = [r["drag"] for r in runs]
            errors = [abs(r["drag"]["same"]["inertia"]/r["state"]["reference"]-1) for r in runs]
            test["spin"] = max(errors[2::3])<2.e-6
            test["ordering"] = all(d["soft"]["shift"]>d["same"]["shift"]>d["stiff"]["shift"]
                                and d["soft"]["inertia"]<d["same"]["inertia"]<d["stiff"]["inertia"]
                                and max(v["error"] for v in d.values())<1.e-9 for d in spin)
            rotation = dict(signed=spin[-1],error=errors)
        issues = [name for name,ok in test.items() if not ok]
        if issues:
            flags.append([label,issues])
        summary[label] = dict(state=runs[-1]["state"],rotation=rotation,difference=signed,
            grid=spread,refine=last,determinant=det,reversal=reversal,delay_difference=delay,
            delay_refinement=ratio,without_source=maximum(b["without_source"]),
            phases=b if star.split("-")[0] in w.x.t.D["frozen_before_transfer"] else None)
    for mass,l in product(w.MASSES,grid["ell"]):
        one,two = [summary[f"{v}-{mass}/{l}"] for v in w.x.t.D["frozen_before_transfer"]]
        diff = angle(one["phases"]["phase"],two["phases"]["phase"])
        bound = sum(max(v["grid"],v["refine"],*v["difference"][2::3]) for v in (one,two))
        # Avoid the phase wrapping boundary and require margin over numerical changes.
        usable = (abs(diff)>5*bound)&(abs(diff)<np.pi-5*bound)
        key = mass+"/"+l
        pairs[key] = dict(early_minus_late=diff.tolist(),margin_scale=bound,
                          resolved=usable.tolist(),delay_difference=np.subtract(
                          one["phases"]["delay"],two["phases"]["delay"]).tolist())
    return dict(inputs=hashes,archive=frozen,flags=flags,groups=summary,pairs=pairs,
                omega=w.OMEGA.tolist(),max_phase_difference=max(max(v["difference"][2::3])
                for v in summary.values()),max_mesh=max(v["grid"] for v in summary.values()),
                max_delay_difference=max(v["delay_difference"] for v in summary.values()),
                missing=["plain-1.51","plain-1.90"])


if __name__=="__main__":
    evidence("summary",compare())
    verdict("diagnostic")
