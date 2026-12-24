"""Join the frozen studies, propagate one calibration and test how uniquely it transfers."""
from pathlib import Path
import json
import sys
import numpy as np
from rip_queue.data import sha
from rip_queue.study_inputs import load
from rip_queue.science import evidence,verdict
from .. import device
from . import tasks,angular,exchange


def read_packets(check):
    record = json.loads((tasks.ROOT/"jobs.json").read_text())
    plan = record["regression"].copy()
    for study in record["studies"]:
        group = study["study"]
        key = study["check" if check else "score"]
        plan[key] = dict(recipe=group+("-check" if check else "-score"),
                         revision=study["revision"],parameters={},after=[] if check else study["inputs"])
    packets,hashes = load(plan)
    controls = {}
    reports = {}
    for key,files in packets.items():
        spec = plan[key]
        name = spec["recipe"]
        if name.startswith("origin-"):
            group = name.rsplit("-",1)[0]
            r = files["reading.json" if check else "report.json"]
            expected = dict(**tasks.manifest(),plan=sha(Path("rip_queue/studies")/(group+".json")))
            if r["archive"]!=expected or (not check and sorted(r["inputs"])!=sorted(spec["after"])):
                raise ValueError("unmatched study "+group)
            reports[group.removeprefix("origin-")] = r["summary"]
        elif name=="simulator-tests":
            controls[name] = files[name+".json"]
        elif name=="parity-register":
            row = files["parity.json"]
            controls["priority/"+row["preparation"]] = {k:row[k] for k in ("outcomes","reference_passing")}
        elif name=="measurement-replay":
            row = files["measurements.json"]
            controls["measurements/"+row["preparation"]] = {k:row[k] for k in ("scores","cases","observations")}
    if len(controls)!=5 or len(reports)!=6:
        raise ValueError("control list")
    return reports,hashes,controls


def detector_envelope(data,result):
    # Every pair meeting the long-window threshold, including nearly optimal alternatives.
    mix = device.mix(48)
    names = angular.labels(data)[18:]
    limits = {}
    for cut in (result["fit"]+.05,result["fit"]+.20,2.):
        limits[cut] = dict(fits=0,transfers=0,low=np.full(len(names),np.inf),high=np.full(len(names),-np.inf))
    for block in np.array_split(mix,175):
        w = (block[:,None,:,None]*mix[None,:,None,:]).reshape(-1,9)
        fit = abs(angular.residuals(*data[15.],w)).max(axis=1)
        keep = fit<=2.
        if not keep.any():
            continue
        scores = angular.readout(data,w[keep])[:,18:]
        for cut,row in limits.items():
            selected = scores[fit[keep]<=cut]
            if not len(selected):
                continue
            row["fits"] += len(selected)
            row["transfers"] += int((abs(selected).max(axis=1)<=2.).sum())
            row["low"] = np.minimum(row["low"],selected.min(axis=0))
            row["high"] = np.maximum(row["high"],selected.max(axis=0))
    if (limits[2.]["fits"],limits[2.]["transfers"])!=(result["training"],result["all_windows"]):
        raise ValueError("directional calibration count changed")
    for row in limits.values():
        for field in ("low","high"):
            row[field] = dict(zip(names,row[field],strict=True))
    return limits


def carry(reports):
    angles = reports["angular"]["primary"]
    directions = np.array([np.outer(*angles[k]["directions"]).ravel() for k in ("48","same")])
    weights = np.vstack([directions,np.full(9,1/9)])
    baseline = angular.experiment(*angular.PRIMARY.split("/"))
    labels = angular.labels(baseline)
    tested = angular.readout(baseline,weights)
    optical = reports["link"]["primary"]["models"]["both/0.000"]["widths"]
    for row,source in zip(tested,(angles["48"]["widths"],angles["same"]["widths"],optical["receiver"]),strict=True):
        np.testing.assert_allclose(row,[source[k] for k in labels],atol=1.e-10,rtol=0.)
    limits = detector_envelope(baseline,angles["48"])
    alternatives = {"log":reports["exchange"]["primary"],**reports["amplitude"]["alternatives"]}
    out = {}
    for study,v in alternatives.items():
        for law,model in v["models"].items():
            s = np.asarray(model["trajectory"])
            if len(s)!=999 or abs(s.mean()-model["survival"])>1.e-10:
                raise ValueError("missing storage history")
            result = {}
            for split in ("detector","paired"):
                data = angular.experiment("diffusion","count","redistribute","accepted",split,s)
                if not data:
                    raise ValueError("missing source calibration")
                for name,row in zip(("separate","same","equal"),angular.readout(data,weights),strict=True):
                    result[split+"/"+name] = dict(training=max(abs(row[:18])),reserved=max(abs(row[18:])),
                                                 widths=dict(zip(labels,row,strict=True)))
            out[study+"/"+law] = dict(idle_max=np.max(abs(np.asarray(v["idle_widths"]))),
                protected=model["groups"]["wP"]["central"],unprotected=model["groups"]["woP"]["central"],
                z_max=np.max(abs(np.asarray(v["population_transfer"]))),receiver=result)
    return dict(observation=optical,reference=angles,band=limits,carried=out)


def assessment(check):
    reports,inputs,controls = read_packets(check)
    results = {}
    for kind in ("exchange","amplitude"):
        cases = reports[kind]["cases"]
        result = dict(idle=[],centres=[],envelopes=[])
        for k,r in cases.items():
            if r["idle_max"]>2.:
                continue
            result["idle"].append(k)
            for law,m in r["models"].items():
                for field,target in (("centres","centres"),("misses","envelopes")):
                    if not any(m[field]):
                        result[target].append(k+"/"+law)
        results[kind] = result
    angular_cases = reports["angular"]["cases"]
    results["angular"] = {level:{k:r[level] for k,r in angular_cases.items() if
                         "unavailable" not in r and r[level]["fit"]<=2. and r[level]["reserved"]<=2.}
                         for level in ("12","24","48","same")}
    link = reports["link"]["cases"]
    bounds = reports["ceiling"]["cases"]
    return dict(pilot=check,inputs=inputs,controls=controls,agreement=results,
                links={k:v["survivors"] for k,v in link.items() if v["survivors"]["links"]},
                exclusions={test:[k for k,v in bounds.items() if v[test]] for test in next(iter(bounds.values()))},
                ceiling=reports["ceiling"]["primary"],receiver=carry(reports),
                loop=reports["loop"]["primary"],simulation_flags=reports["loop"]["flags"])


if __name__=="__main__":
    result = assessment(sys.argv[1]=="pilot")
    evidence("comparison",json.loads(json.dumps(result,default=tasks.clean,allow_nan=False)))
    verdict("diagnostic")
