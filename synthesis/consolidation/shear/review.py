"""Cross the five studies without replacing the original measurements or retuning stars."""
import json
from pathlib import Path
from rip_queue.data import sha
from rip_queue.science import evidence,verdict
from rip_queue.study_inputs import load
from . import axial,binary,binary_score,contours,receiver

HERE = Path(__file__).parent


def read(name):
    return json.loads((HERE/(name+".json")).read_text())


def evaluate():
    plan = read("jobs")
    expected = {r["id"]:r for r in plan["controls"]}
    for study in plan["studies"]:
        expected[study["score"]] = dict(recipe=study["study"]+"-score",revision=study["revision"],
            parameters={},count=study["total"]-1,after=study["inputs"])
    packets,hashes = load(expected)
    prior = {r["recipe"]:packets[r["id"]] for r in plan["controls"]}
    tests = {k:v["checks.json"]["tests"] for k,v in prior.items() if k.endswith("-check")}
    if sorted(tests.values())!=[3,3,3,4,4]:
        raise ArithmeticError("lost tests")
    shell = prior["shell-audit"]["audit.json"]
    if shell!=read("../dynamics/audit"):
        raise ValueError("unmatched prior stellar campaign")
    old = prior["transfer-arrival-score"]["comparison.json"]
    for field,v in receiver.OLD.items():
        key = "light_speed" if field=="reference" else field
        if any(old[key][law]!=data for law,data in v.items()):
            raise ValueError("changed station controls")
    scores = {s["study"].removeprefix("shear-"):packets[s["score"]]["summary.json"]
              for s in plan["studies"]}
    for key in ("vacuum","receivers","axial","binary","nicer"):
        if scores[key]!=read(key):
            raise ValueError("changed saved score "+key)
    for name,module in (("axial",axial),("binary",binary),("receivers",receiver),("nicer",contours)):
        if scores[name]["archive"]!=module.archive():
            raise ValueError("changed physical inputs "+name)
    if scores["binary"]["receivers"]!=sha(binary_score.SOURCE):
        raise ValueError("different receiver scan")
    output = {}
    for name in scores["nicer"]["frozen"]:
        stars = scores["nicer"]["rows"][name]
        history = shell["selected"][name]
        binary_data = scores["binary"]["selected"][name]
        rotation = scores["axial"]["groups"][name+"-1.3375/2"]["rotation"]["signed"]["same"]
        if abs(rotation["inertia"]/scores["binary"]["rows"][name]["central"]-1)>2.e-6:
            raise ArithmeticError("different spin solutions")
        output[name] = dict(earlier=history["transfer"]["third"],spin=stars["spin"],
            static=stars["static"],rotation=rotation,
            timing={k:dict(common=v["common"]["shared_ppm"],angular=v["angular"]["shared_ppm"],
                      unit=v["common"]["unit"]) for k,v in binary_data.items()})
    return dict(inputs=hashes,tests=tests,total=sum(s["total"] for s in plan["studies"]),
                issues={k:r["flags"] for k,r in scores.items()},selected=output,
                vacuum=scores["vacuum"]["max_same"],arrival=scores["receivers"]["fine"],
                axial_error=scores["axial"]["max_phase_difference"],prior=shell["prior"])


if __name__=="__main__":
    evidence("comparison",evaluate())
    verdict("diagnostic")
