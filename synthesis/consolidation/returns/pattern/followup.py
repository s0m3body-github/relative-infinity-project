"""Report formation and weak readout separately. No inference of simultaneous success."""
from rip_queue.science import evidence, verdict
from rip_queue.study_inputs import load
from . import emission, formation, motion
from .review import read


def evaluate():
    plan = read("followup")
    expected = {r["id"]:r for r in plan["controls"]}
    for study in plan["studies"]:
        expected[study["score"]] = dict(recipe=study["study"]+"-score",revision=study["revision"],
            parameters={},count=study["total"]-1,after=study["inputs"])
    packets, hashes = load(expected)
    prior = {r["recipe"]:packets[r["id"]] for r in plan["controls"]}
    tests = {k:v["checks.json"]["tests"] for k,v in prior.items() if k.endswith("-check")}
    review = prior["recurring-review"]["comparison.json"]
    if review!=read("review") or sorted(tests.values())!=[3,4]:
        raise ArithmeticError("changed controls")
    scores = {s["study"].removeprefix("recurring-"):packets[s["score"]]["summary.json"]
              for s in plan["studies"]}
    for key,module in (("formation",formation),("emission",emission)):
        if scores[key]["archive"]!=module.archive():
            raise ValueError("changed physical inputs "+key)
    cases = scores["formation"]["groups"]
    candidates = scores["formation"]["candidates"]
    selected = {}
    for key in candidates:
        r = cases[key]["grid"][-1]
        a,b = r["early"],r["late"]
        both = (a["shape"] is not None and a["shape"]>.98 and a["residual"]<.1
                and abs(a["rate_difference"])<.01 and a["left"]>0>a["right"])
        selected[key] = dict(both=both,early=a,late=b,refinement=cases[key]["step"])
    detector = scores["emission"]["groups"]
    transport = {}
    for d in motion.D:
        for a in emission.GRID["angle"]:
            for k in emission.GRID["coupling"]:
                tag = "/".join((d,a,k))
                samples = {s:detector["/".join((d,a,s,k))] for s in emission.GRID["launch"]}
                signs = [samples[s]["grid"][-1]["far"] for s in ("-0.4","0.4")]
                reversal = None if None in signs else signs[0]["right"]["rate"]-signs[1]["left"]["rate"]
                transport[tag] = dict(reversal=reversal,clean_coast=all(not samples[s]["issues"]
                    for s in ("-0.4","0","0.4")),rows={s:{key:r.get(key) for key in
                    ("rate_error","velocity_error","mesh","relative","phase_residual","issues")}
                    for s,r in samples.items()})
    return dict(inputs=hashes,tests=tests,total=sum(s["total"] for s in plan["studies"]),
                issues={k:r["flags"] for k,r in scores.items()},retained=selected,receiver=transport,
                earlier=review["conditional"],simultaneous_test=False,parity_change=False)


if __name__=="__main__":
    evidence("comparison",evaluate())
    verdict("diagnostic")
