"""Audit all four studies and the original regressions with frozen role and input IDs."""
import json
from pathlib import Path
from rip_queue.study_inputs import load
from rip_queue.science import evidence,verdict

def main():
    plan=json.loads(Path(__file__).with_name("parents.json").read_text())
    packets,hashes=load(plan)
    controls={}
    reports={}
    priority={}
    records={}
    for job,files in packets.items():
        spec=plan[job]
        recipe=spec["recipe"]
        params=spec["parameters"]
        if not files:
            raise ValueError("empty result "+job)
        if recipe=="measurement-replay":
            r=files["measurements.json"]
            reports[params["preparation"]]={k:r[k] for k in ("cases","scores","observations")}
        elif recipe=="parity-register":
            priority[params["preparation"]]=files["parity.json"]
        elif "after" in spec:
            item,=files.values()
            if set(item["inputs"])!=set(spec["after"]):
                raise ValueError("lost analysis inputs")
            records[recipe]=item
        else:
            name=recipe+"/"+params["mode"] if params else recipe
            entry,=files.values()
            if recipe=="cells-stress":
                controls[name]=len(entry["checks"])
            elif recipe=="simulator-tests":
                controls[name]=entry
            elif "readings" in entry:
                controls[name]=sorted(entry["readings"])
            else:
                controls[name]=entry["tests"]
    if set(reports)!={"ideal","stage-survival"} or set(priority)!=set(reports):
        raise ValueError("missing preparation")
    geometry=records["cells-geometry"]
    material=records["cells-star-review"]
    detector=records["cells-bond-review"]
    paths=records["cells-path-review"]
    links={}
    for name,row in geometry["shapes"].items():
        panel=paths["groups"][name+"/65536"]
        if len(panel["seeds"])!=4 or panel["seeds"]!=list(range(135771,135775)):
            raise ValueError("unmatched growth seeds")
        links[name]=dict(near_three=row["near_three"],radii=row["radius_dimensions"],
                 shortcut=row["scales"]["65536"]["shortcut"],counts=panel["contacts"],
                 deep={k:v for k,v in panel["cases"].items() if "/deep/" in k})
    stars={}
    for name,row in material["laws"].items():
        stars[name]=dict(optical=row["exterior"].get("nominal",row["exterior"].get("priors")),
            s2=row["exterior"]["s2"],
            dwarf=[r["optical_z"] for r in row["curves"]["helium"]["branches"]["0"]],
            materials={k:dict(flags=c["flags"],witness=row["curves"][k]["heavy_minus_2sigma"],
                             counts=c["summary"],central=[
                    dict(gates=s["gates"],ppm={law:r["ppm"] for law,r in s["scores"].items()})
                    for s in c["samples"] if s["offsets"]==["0","0"]])
                       for k,c in row["comparisons"].items()})
    pair=detector["measurements"]
    evidence("comparison",dict(inputs=hashes,checks=controls,registered=reports,priority=priority,
        controls_resolved=geometry["controls_resolved"],dimension_screen=geometry["interpretable"],
        geometry=links,material=stars,paired_probes=detector["paired"],simulation_flags=detector["flags"],
        delft=pair["delft"],ion_misses={k:{m:f["transfer"]["missed"] for m,f in v["models"].items()}
                                       for k,v in pair["ions"].items()},
        scope="Compare mechanisms separately. An average loop count is not an integer stellar law."))
    verdict("diagnostic")


if __name__=="__main__":
    main()
