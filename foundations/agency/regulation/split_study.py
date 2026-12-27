"""Score distinguishability and all twelve possible handoffs after each schedule."""
from fractions import Fraction as F
import json
from pathlib import Path
from synthesis.consolidation.world.relational.reflector.batch import run, tests
from . import split as s
from . import choice_study as previous
from . import record_study as earlier

D = Path(__file__).parent
FILES = [*previous.FILES, *earlier.FILES, *(D/f for f in ("choice_study.py", "record_study.py",
         "choices.json", "access.json", "split.md", "split-push.json", "split.py", "test_split.py")),
         f"rip_queue/studies/agency-split.json", f"rip_queue/recipes/agency-split-run.json",
         f"rip_queue/recipes/agency-split-score.json"]
QUANTUM = [f"q-{i}-{j}" for i in range(len(s.SQUARES)) for j in range(len(s.LAMBDA))]
PARTS = ["tests", *QUANTUM, *previous.KEYS]


def read(name):
    data = json.loads((D/name).read_bytes())
    if data["flags"]:
        raise ValueError(name)
    return data["results"]


def evaluate(part):
    if part == "tests":
        return tests(*[__package__+".test_"+k for k in ("split", "record", "choice")])
    if part.startswith("q-"):
        return s.record_test(*map(int, part.split("-")[1:]), read("access.json"))
    return s.release(*map(int, part.split("-")))


def review(rows):
    flags, totals, delta = [], {}, 0.
    earlier_choices = read("choices.json")
    for k in previous.KEYS:
        if (rows[k]["error"] != earlier_choices[k]["rates"]
                or rows[k]["active"] != earlier_choices[k]["effects"]):
            flags.append(k)
    for name in QUANTUM:
        row = rows[name]
        square, lam = F(row["square"]), F(row["lam"])
        ok = {m: [0, 0] for m in ("error", "success", "always", "never")}
        for k in previous.KEYS:
            for rate in map(F, rows[k]["error"]):
                for key, p in zip(ok, (rate, 1-rate, F(1), F(0)), strict=True):
                    # The gate is observed. Each branch has its own best exterior.
                    risk = p*row["risks"]["timely"][0]+(1-p)*row["risks"]["withheld"][0]
                    target = 9*(1+float(p*lam)*float(1-square)**.5)/256
                    delta = max(delta, abs(target-risk))
                    ok[key][0] += int(s.safe(p, square, lam))
                    ok[key][1] += int(p == 0 or row["timely_safe"])
        totals[name] = ok
    if delta > 1e-13:
        flags.append("handoff")
    return dict(flags=flags, tests=rows["tests"]["tests"], discrepancy=delta,
                columns=["mean passes", "all reachable gate values pass"], passes=totals,
                order=["arms bit", "arms parity", "through bit", "through parity"])


if __name__ == "__main__":
    run("agency-split", PARTS, FILES, evaluate, review)
