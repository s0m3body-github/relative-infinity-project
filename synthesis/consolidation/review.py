"""Cross the registered and exploratory records without allowing any promotion between them."""
import json
from math import sqrt,hypot
from pathlib import Path
from rip_queue.data import sha
from rip_queue.study_inputs import load
from rip_queue.science import evidence, verdict
from synthesis.relativity.parity import clocks
from . import balance as b


def check_anchors(data):
    if b.DATA["campaigns"]!=data["campaigns"]:
        raise ValueError("timing input drift")
    for gas,rows in b.DATA["seeds"].items():
        for offset,items in rows.items():
            previous = data["laws"]["tov"]["curves"][gas]["branches"][offset]
            for item,source in zip(items,previous,strict=True):
                if any(source[k]!=v for k,v in item.items()):
                    raise ValueError("lost seed")
    for law,rows in b.DATA["reference"].items():
        for gas,record in rows.items():
            source = data["laws"][law]["curves"][gas]
            if any(record[k]!=source[k] for k in ("heavy_minus_2sigma","flags")):
                raise ValueError("heavy control")
            for offset,stars in record["branches"].items():
                for x,y in zip(stars,source["branches"][offset],strict=True):
                    if any(y[k]!=v for k,v in x.items()):
                        raise ValueError("reference mismatch")


def phase_checks(profiles):
    # E^2 = (mf)^2 + (s p)^2, m=1, c=1. The energy slopes give
    # group speed and weak-tag phase rate in the same asymptotic label.
    rows = []
    lab = clocks.run("proper",0,0.)
    for stars in profiles.values():
        for star in stars:
            if not star["resolved"]:
                continue
            f = star["surface_clock"]
            ratio = (1-f)/(1+f)
            C = 1/(1-ratio*star["exterior_mean"])
            psi,chi = C*(1+ratio),C*(1-ratio)
            h,T = psi**2,psi*chi
            speed = f*f/T
            for u in (0.,.03,.064,lab["lithium"]["beta"],sqrt(1-1/29.33**2)):
                p = h*u/clocks.rate("proper",u)
                E = hypot(f,speed*p)
                dx = speed**2*p/E
                derivative = f*f/E
                rows.append(max(abs(h*speed/f-1),abs(h*dx/f-u),
                         abs(derivative-(E-p*dx)),abs(derivative/f-clocks.rate("proper",u))))
    if not rows or max(rows)>1.e-10:
        raise ArithmeticError("phase, emission and propagation disagree")
    return dict(max_difference=max(rows),tested=len(rows))


def summarize(row):
    central = row["central"]
    all_rows = [v for v in row["pairs"].values() if v["resolved"] and v["rising"] and v["spin"]]
    result = {}
    for gas,c in central.items():
        valid = [v for key,v in row["pairs"].items() if key.startswith(gas+"/")
                 and v["resolved"] and v["rising"] and v["spin"]]
        result[gas] = dict(central=c,eligible_pairs=len(valid),
            timing=sum(v["timing"] for v in valid),cold_optical=sum(v["cold_optical"] for v in valid),
            range=[min(v["ppm"] for v in valid),max(v["ppm"] for v in valid)] if valid else [])
    flat = [s for rows in row["profiles"].values() for s in rows if s["resolved"]]
    def worst(name):
        return max(abs(s.get(name,0.)) for s in flat)
    return dict(materials=result,eligible=len(all_rows),phase=phase_checks(row["profiles"]),
                control=worst("control_error"),moment=worst("moment_error"),virial=worst("virial_error"),
                mass=worst("mass_error"),inertia_resolution=worst("error"),radius=worst("radius_disagreement"),
                mean_outside=worst("exterior_mean"),inertia_difference=max(abs(s["inertia"]-1) for s in flat))


def review():
    spec = json.loads((b.HERE/"parents.json").read_text())
    packets,hashes = load(spec)
    def parent(name,file="comparison"):
        key, = [k for k,r in spec.items() if r["recipe"]==name]
        return packets[key][file+".json"]
    old = parent("cells-star-review","material")
    check_anchors(old)
    cells = parent("cells-review")
    registry = parent("consolidation-ledger","ledger")
    if registry!=json.loads((b.HERE/"ledger.json").read_text()):
        raise ValueError("publication register changed")
    validation = parent("origin-verification")
    connection = parent("origin-review")
    if validation["pilot"] or connection["pilot"] or len(validation["cases"])!=900:
        raise ValueError("incomplete observer controls")
    new = parent("consolidation-score")
    key, = [k for k,r in spec.items() if r["recipe"]=="consolidation-score"]
    if new["anchors"]!=sha(b.INPUT) or sorted(new["inputs"])!=sorted(spec[key]["after"]):
        raise ValueError("incomplete matched runs")
    by_law = {k:summarize(row) for k,row in new["groups"].items()}
    reference = {k:old["laws"][v]["exterior"] for k,v in (("0","once1"),("1","tov"))}
    if reference["0"]!=reference["1"]:
        raise ValueError("exterior predictions differ")
    return dict(inputs=hashes,profile_flags=new["flags"],checks=parent("consolidation-check","checks"),
                controls=connection["controls"],sampled=by_law,outer=reference,
                tagged=registry["preparations"]["ideal"]["tagged"],
                wider=registry["preparations"]["ideal"]["wider"],
                laboratory=clocks.run("proper",0,0.),graph_screen=cells["dimension_screen"],
                repetitions=connection["loop"],simulation_flags=connection["simulation_flags"],
                detector=dict(tested=len(validation["cases"]),summary=validation["consistency"],
                              all_panels=validation["all_panels"],
                              example=validation["cases"]["0/diffusion/fidelity/redistribute/accepted"]),
                scope="No case in the published register is changed by a conditional calculation.")


if __name__=="__main__":
    evidence("comparison",review())
    verdict("diagnostic")
