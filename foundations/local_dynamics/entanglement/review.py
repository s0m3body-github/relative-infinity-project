"""Check pinned parents and separate empirical discriminants from predictions."""
import json
from pathlib import Path
import numpy as np
from rip_queue.data import sha
from rip_queue.parallel_reductions import verified_steps
from rip_queue.science import evidence, verdict

ROOT = Path(__file__).parent


def collect():
    refs = json.loads((ROOT/"jobs.json").read_text())["studies"]
    expected = {r["score"]:(r["study"]+"-score",r["revision"]) for r in refs}
    for r in json.loads((ROOT/"pilots.json").read_text()):
        expected[r["id"]] = r["recipe"],r["revision"]
    inputs, data = {}, {}
    for path in Path("/parents").glob("*.json"):
        content = json.loads(path.read_bytes())
        run = content["run"]
        if (path.stem != run["id"] or run["status"]!="completed"
            or expected[path.stem] != (run["recipe"],run["revision"])
            or not verified_steps(run,content["receipts"])):
            raise ValueError(f"Unexpected result {path.name}")
        inputs[path.stem] = sha(path)
        key = run["recipe"]
        if key.endswith("-score"):
            data[key[:-6]] = content["files"]["summary.json"]["data"]
        elif content["files"]["checks.json"]["data"]["passed"] < 1:
            raise ValueError("No controls replayed")
    if set(inputs)!=set(expected):
        raise ValueError("Missing parents")
    return inputs,data


def review():
    inputs, data = collect()
    bell = data["ent-delft"]
    trials = [{k:z[k] for k in ("S","se","wins","n","p")} for z in bell["primary"]]
    forecast = {m:sum(part[m]["predicted_wins"] for part in bell["transfer"].values())
                for m in ("symmetric_local","joint","ideal")}
    pairs = data["ent-pairs"]
    molecular = {p:{k:r[k] for k in ("old","rms","population_box","gain_from_other",
                                       "harmonic","product_cap","conditional_gap")}
                 for p,r in pairs["holdout"].items()}
    fig = data["ent-purity"]
    sensitivity = np.asarray(list(fig["sensitivity"].values()))
    nominal = fig["nominal"]
    loop = data["ent-loop"]
    trigger = data["ent-trigger"]
    n = trigger["largest"]
    cases = {}
    for g in ("4","4.1"):
        rows = trigger["scores"][f"{n}/{g}"]
        ref = trigger["reference"][g]
        phases = [str(i) for i in range(8)]
        cases[g] = dict(fixed=rows["fixed"],locked=rows["0"],half_turn=rows["4"],
                        driven=ref["0"],uniform_discrete=ref["eight_phase_mean"],
                        signed_rms_differences=[rows[i]["purity"][0]-ref[i]["purity"][0]
                                                for i in phases])
    return dict(inputs=inputs, delft=dict(trials=trials, second_run_forecast=forecast),
                pairs=molecular, pair_checks=pairs["checks"],
                s5=dict(paired=nominal["paired"],internal=nominal["internal"],
                        models=nominal["models"], sensitivity_min=sensitivity.min(0).tolist(),
                        sensitivity_max=sensitivity.max(0).tolist()),
                rotating={k:loop["samples"][k]["50"] for k in ("0/3","16/3")},
                full=cases, largest=n, flip_error=max(trigger["flip"].values()),
                half_step=max(v["half_step"] for v in trigger["checks"].values()),
                to_largest_from_48=max(v["to_largest"] for k,v in trigger["checks"].items()
                                       if k.startswith("48/")))


if __name__=="__main__":
    evidence("review",review())
    verdict("diagnostic")
