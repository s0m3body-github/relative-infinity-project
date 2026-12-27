"""Reuse actual error latches. Score a separate isolated trial at each handoff."""
from fractions import Fraction as F
import json
from pathlib import Path
from synthesis.consolidation.world.relational.reflector.batch import run, tests
from . import setting as s
from . import choice_study as previous
from ..rule_study import FILES as ORIGINAL

D = Path(__file__).parent
FILES = [*previous.FILES, *ORIGINAL, *(D/f for f in ("choice_study.py", "choices.json",
         "../rule_study.py", "setting-plan.md", "setting-push.json", "setting.py", "test_setting.py")),
         f"rip_queue/studies/agency-setting.json", f"rip_queue/recipes/agency-setting-run.json",
         f"rip_queue/recipes/agency-setting-score.json"]
PARTS = ["tests", *(f"{key}-{j}" for key in previous.KEYS for j in range(3))]


def evaluate(part):
    if part == "tests":
        return tests(__package__+".test_setting", __package__.rsplit(".", 1)[0]+".test_rule")
    key, index = part.rsplit("-", 1)
    v = F(int(index), 2)
    truth = previous.c.target(*map(int, key.split("-")))
    errors = previous.c.react(truth, previous.c.TAPES)["error"]
    rates = json.loads((D/"choices.json").read_bytes())["results"][key]["rates"]
    flags, records = [], []
    for t, rate in enumerate(rates):
        p = F(int(((errors >> t) & 1).sum()), len(errors))
        if p != F(rate):
            flags.append([t, "latch"])
        for reverse in (False, True):
            row = s.trial(p, v, reverse)
            if row["flags"]:
                flags.append([t, reverse, row["flags"]])
            records.append(row)
    return dict(records=records, flags=flags)


def review(rows):
    flags, totals, residual = [], {}, 0.
    for j in range(3):
        data = [z for key in previous.KEYS for z in rows[f"{key}-{j}"]["records"]]
        residual = max(residual, max(z["residual"] for z in data))
        totals[str(F(j, 2))] = {}
        for direction in (False, True):
            sub = [z for z in data if z["reverse"] == direction]
            label = "XZ" if direction else "ZX"
            totals[str(F(j, 2))][label] = {
                name: {k: sum(z[name][k] for z in sub) for k in sub[0][name]}
                for name in ("beats", "fixed_beats")}
            for z in sub:
                p = F(z["p"])
                if (z["beats"]["private"] != z["beats"]["late"]
                        or z["beats"]["copy-1"] or (not j and any(z["beats"].values()))
                        or (j == 2 and z["beats"]["private"] != (0 < p < 1))
                        or any(win and not z["beats"][k] for k, win in z["fixed_beats"].items())):
                    flags.append([label, j, str(p)])
    return dict(flags=flags, tests=rows["tests"]["tests"], superior=totals, residual=residual,
                balanced=rows["1-1-2"]["records"][2])


if __name__ == "__main__":
    run("agency-setting", PARTS, FILES, evaluate, review)
