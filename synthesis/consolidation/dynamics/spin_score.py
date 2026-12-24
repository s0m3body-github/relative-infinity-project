"""Cross the Double Pulsar projections against the fixed radius and tidal evidence."""
from itertools import product
import json
from pathlib import Path
from rip_queue.parallel_reductions import parents
from rip_queue.science import evidence,verdict
from rip_queue.data import sha
from . import spin as x

HERE = Path(__file__).parent
AXES = x.m.AXES


def get():
    packets,hashes = parents("shell-rotation")
    entries = {}
    frozen = x.archive()
    for par,files in packets:
        r = files["reading.json"]
        if par!=r["parameters"] or frozen!=r["inputs"]:
            raise ValueError("unmatched orbital calibration")
        key = tuple(par[k] for k in ("name","axis","law","layers"))
        if key in entries or len(r["rows"])!=9:
            raise ValueError("mass table incomplete")
        entries[key] = r
    if set(entries)!=set(product(x.t.ARCHIVE,AXES,x.LAWS,x.LAYERS)):
        raise ValueError("incomplete spin comparison")
    return entries,hashes


def evaluate(entries):
    old = json.loads((HERE/"results.json").read_text())
    rows,flags,selected = {},[],{}
    for name,law in product(x.t.ARCHIVE,x.LAWS):
        label = name+"/"+law
        grid = [entries[name,a,law,n] for a,n in product(AXES,x.LAYERS)]
        best = grid[-1]
        fine = [grid[2],grid[-1]]
        issues = []
        def check(tag,condition):
            if not condition:
                issues.append(tag)
        check("background",max(max(r["old_radius_error"],r["orbit_mass_error"]) for z in grid
                                for r in z["rows"])<5e-6)
        check("work",max(r["work"] for z in grid for r in z["rows"])<1e-9)
        check("interpolation",max(z["interpolation"] for z in grid)<=2e-8)
        error = max(abs(a["inertia"]/b["inertia"]-1) for a,b in zip(fine[0]["rows"],fine[1]["rows"]))
        check("grid",error<2e-6)
        if law=="stress":
            check("reference",max(z["mismatch"] for z in fine)<2e-6)
        comparison = {}
        for branch in x.clock.MODELS:
            modes = [r["models"][branch] for r in grid]
            if any("unresolved" in row for row in modes):
                issues.append(branch+"/projection")
                comparison[branch] = [row.get("unresolved") for row in modes]
                continue
            counts = {field:[row[field] for row in modes] for field in ("count","joint95","plus_wave","old","tight","empty")}
            check(branch+"/counts",all(v[2]==v[-1] for v in counts.values()) and set(counts["count"])=={129})
            comparison[branch] = dict(counts=counts,nominal=modes[-1]["nominal"],
                residuals=modes[-1]["nominal_z"],inside=modes[-1]["inside"],outside=modes[-1]["outside"])
        rows[label] = dict(flags=issues,relative_error=error,mismatch=[v["mismatch"] for v in grid],
            interpolation=[v["interpolation"] for v in grid],mid=best["rows"][4],timing=comparison)
        if issues:
            flags.append([label,issues])
        if name in x.t.D["frozen_before_transfer"] and law=="stress":
            prior = old["transfer"]["selected"][name]
            if not prior["frozen"] or x.t.ARCHIVE[name]["label"] not in old["screen"]["core"]["central"]:
                raise ValueError("changed selection")
            selected[name] = dict(prior=prior,spin=rows[label])
    return dict(flags=flags,selected=selected,rows=rows,parity=old["parity"],
                source=sha(HERE/"results.json"),leading=x.clock.leading_box())


if __name__=="__main__":
    entries,hashes = get()
    evidence("summary",dict(inputs=hashes,archive=x.archive(),**evaluate(entries)))
    verdict("diagnostic")
