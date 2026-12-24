"""Cross the photon reconstruction with every matching withheld detector panel."""
import json
import sys
from pathlib import Path
from rip_queue.study_inputs import load
from rip_queue.data import sha
from rip_queue.science import evidence,verdict
from . import tasks,validation


def compare(pilot):
    record = json.loads((tasks.ROOT/"followup.json").read_text())
    plan = {record["joint"]:record["original"]}
    for item in record["studies"]:
        check = pilot and item["study"]=="origin-validation"
        plan[item["check" if check else "score"]] = dict(recipe=item["study"]+("-check" if check else "-score"),
            revision=item["revision"],parameters={},after=[] if check else item["inputs"])
    packets,hashes = load(plan)
    cases = {}
    for key,files in packets.items():
        name = plan[key]["recipe"]
        if name=="origin-review":
            if files["comparison.json"]["pilot"]:
                raise ValueError("pilot supplied in place of previous comparison")
            continue
        slot = "report.json" if name.endswith("-score") else "reading.json"
        r = files[slot]
        if slot=="report.json" and sorted(r["inputs"])!=sorted(plan[key]["after"]):
            raise ValueError("missing study inputs")
        group = name.split("-")[1]
        archive = dict(**tasks.manifest(),plan=sha(Path("rip_queue/studies")/("origin-"+group+".json")),
                      sideband={p.name:sha(p) for p in (tasks.ROOT/"sideband").iterdir() if p.is_file()})
        if group=="validation":
            archive["storage"] = sha(tasks.ROOT/"validation"/"storage.json")
        if archive!=r["archive"]:
            raise ValueError("archive mismatch")
        cases[group] = r["summary"]
    study = cases["validation"]
    baseline = cases["sideband"]["primary"]["screen"]["separate"]["half"]
    for k,v in baseline["receiver"].items():
        if abs(v-study["primary"]["48"]["all"]["widths"][k])>1.e-9:
            raise ValueError("cannot reproduce original detector "+k)
    out = {}
    for key,case in study["cases"].items():
        material,shape,anchor,history,bar = key.split("/")
        # Link readings precede storage, material vs characterization allocation and readout.
        bounds = {}
        for mode in ("histogram","equal","during","after"):
            prefix = f"{shape}/count/{anchor}/{mode}/"
            values = [g["separate"]["half"]["max_link"] for k,g in cases["sideband"]["cases"].items()
                      if k.startswith(prefix)]
            if len(values)!=3 or max(values)-min(values)>1.e-9:
                raise ValueError("link result depends on the later memory")
            bounds[mode] = values[0]
        passing = [k for k in validation.GROUPS if case[k]["both"]]
        out[key] = dict(link=bounds,receiver=passing,all_click_controls=passing if max(bounds.values())<=2 else [],
                        all_panels=len(passing)==len(validation.GROUPS) and max(bounds.values())<=2,
                        failed={k:case["72"][k]["failed"] for k in validation.GROUPS},
                        change={k:case[k]["change"] for k in validation.GROUPS})
    if not pilot and len(out)!=900:
        raise ValueError("incomplete panel study")
    summary = {}
    for k in validation.GROUPS:
        matched = [name for name,r in out.items() if k in r["all_click_controls"]]
        summary[k] = dict(count=len(matched),by_material={m:sum(key.startswith(m+"/") for key in matched)
                              for m in ("0","0.25","0.5","0.75","1")})
    return dict(pilot=pilot,inputs=hashes,consistency=summary,primary=study["primary"],
                all_panels=[name for name,r in out.items() if r["all_panels"]],cases=out)


if __name__=="__main__":
    evidence("comparison",compare(sys.argv[1]=="pilot"))
    verdict("diagnostic")
