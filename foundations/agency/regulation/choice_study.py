"""Audit every binary action law and reserve two switching periods for transfer."""
from fractions import Fraction as F
from pathlib import Path
from synthesis.consolidation.world.relational.reflector.batch import run, tests
from . import choice as c
from ..prediction_study import FILES as PRIOR

D = Path(__file__).parent
FILES = [*PRIOR, *(D/f for f in ("__init__.py", "protocol.md", "forecast-push.json", "control.md",
         "control-push.json", "choice.py", "test_choice.py", "../prediction_study.py", "../forecast.json")),
         f"rip_queue/studies/agency-regulator.json", f"rip_queue/recipes/agency-regulator-run.json",
         f"rip_queue/recipes/agency-regulator-score.json"]
KEYS = [f"{b}-{s}" for b in c.BLOCKS for s in (0, 1)]
PARTS = ["tests", *KEYS, *(f"{key}-{j}" for key in KEYS for j in range(5))]


def evaluate(part):
    if part == "tests":
        return tests(__package__+".test_choice", __package__.rsplit(".", 1)[0]+".test_prediction")
    args = list(map(int, part.split("-")))
    return (c.case if len(args) == 2 else c.phase_case)(*args)


def review(rows):
    flags = []
    train = [k for k in KEYS if rows[k]["block"] not in (3, 6)]
    held = [k for k in KEYS if k not in train]
    def total(keys, j):
        return sum(rows[k]["tables"][j] for k in keys)
    best = max(range(256), key=lambda j: total(train, j))
    result = {}
    for split, keys in (("train", train), ("held", held)):
        result[split] = {method: str(sum(F(rows[k]["scores"][method]) for k in keys)/len(keys))
                         for method in rows[keys[0]]["scores"]}
        result[split]["table"] = str(F(total(keys, best), c.T*len(keys)))
    for k in KEYS:
        z = rows[k]
        phase = [rows[f"{k}-{i}"] for i in range(5)]
        if (phase[0]["score"] != z["scores"]["deterministic"] or phase[2]["score"] != z["scores"]["fresh"]
                or phase[4]["score"] != z["scores"]["forced"] or phase[2]["dephasing_tv"] > 1e-11):
            flags.append(k)
    cases = {k: dict(fair=rows[k]["scores"]["fresh"], locked=rows[k]["scores"]["deterministic"],
                     trained=rows[k]["tables"][best], donor=rows[k]["donor_tv"],
                     openings=rows[k]["opening"]) for k in KEYS}
    return dict(flags=flags, selected=best, scores=result, cases=cases, tests=rows["tests"]["tests"],
                phase=max(v.get("dephasing_tv", 0) for v in rows.values()),
                match=max(v.get("equivalent", 0) for v in rows.values()),
                interventions=sum(sum(rows[k]["post_replay"]) for k in KEYS))


if __name__ == "__main__":
    run("agency-regulator", PARTS, FILES, evaluate, review)
