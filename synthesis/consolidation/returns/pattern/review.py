"""Audit recurring motion with unchanged inputs, retaining failed branches and older controls."""
import json
from pathlib import Path
from rip_queue.data import sha
from rip_queue.science import evidence, verdict
from rip_queue.study_inputs import load
from . import motion, fall, collision, release, probe

HERE = Path(__file__).parent


def read(key):
    return json.loads((HERE/(key+".json")).read_text())


def evaluate():
    plan = read("jobs")
    expected = {r["id"]:r for r in plan["controls"]}
    for study in plan["studies"]:
        expected[study["score"]] = dict(recipe=study["study"]+"-score",revision=study["revision"],
            parameters={},count=study["total"]-1,after=study["inputs"])
    packets, hashes = load(expected)
    prior = {r["recipe"]:packets[r["id"]] for r in plan["controls"]}
    tests = {k:v["checks.json"]["tests"] for k,v in prior.items() if k.startswith("recurring-")}
    if sorted(tests.values()) != [2,3,3,4,5]:
        raise ArithmeticError("lost a check")
    switch = prior["returns-check"]["reading.json"]["switch"]
    shear = prior["shear-review"]["comparison.json"]
    if abs(switch["changed"]+.96)>1.e-12 or shear!=read("../../shear/comparison"):
        raise ValueError("lost earlier adverse controls")
    scores = {s["study"].removeprefix("recurring-"):packets[s["score"]]["summary.json"]
              for s in plan["studies"]}
    for key in ("motion","fall","collision"):
        if scores[key]!=read(key):
            raise ValueError("changed saved score "+key)
    if scores["motion"]["source"]!=sha(Path(motion.__file__)):
        raise ValueError("changed transport")
    for key,module in (("fall",fall),("collision",collision),("release",release),("probe",probe)):
        if scores[key]["archive"]!=module.archive():
            raise ValueError("changed inputs "+key)
    summary = {}
    for d in motion.D:
        tag = d+"/0.60"
        moving = scores["motion"]["groups"][tag]
        fall_data = scores["fall"]["groups"]
        hit = scores["collision"]["groups"][d+"/0.4/mixed"]
        journey = scores["release"]["groups"]
        signal = scores["probe"]["groups"]
        summary[d] = dict(
            moving={k:moving[k] for k in ("phase_difference","inertia_limit","flux_minus_momentum")},
            acceleration={k:fall_data[tag+"/"+k]["acceleration"]["accel"]["small"][-1]
                          for k in ("mix","both")},
            collision=dict(spread=hit["spread"],right=hit["cases"]["0"]["right"]),
            drive={k:dict(fine=journey[tag+"/"+k]["stats"][-1],step=journey[tag+"/"+k]["mesh"],
                          flags=journey[tag+"/"+k]["flags"]) for k in release.GRID["driver"]},
            signal={s:{k:signal[tag+"/"+s+"/0.4"][k]
                       for k in ("phase","predicted","subtracted","shape","issue")}
                    for s in probe.GRID["speed"]})
    return dict(inputs=hashes,tests=tests,total=sum(s["total"] for s in plan["studies"]),
                issues={k:r["flags"] for k,r in scores.items()},selected=summary,
                conditional=scores["fall"]["conditional_passes"],switch=switch,
                earlier_flags=shear["issues"],parity_change=False)


if __name__=="__main__":
    evidence("comparison",evaluate())
    verdict("diagnostic")
