"""Reproduce the five studies and check unmatched binary readings independently."""
from itertools import product

from .batch import submit
from . import balanced
from .reproduce import MODELS, replay

STUDIES = (*MODELS, "opto")
PARTS = list(map(str, range(len(STUDIES)+len(balanced.PANEL))))


def separate():
    """Distribution over raw triples constrained only by three single rates."""
    from scipy.optimize import linprog
    entries = list(product((0, 1), repeat=3))
    matrix = [[1]*8, *zip(*entries)]
    event = [int(a != b == c) for a, b, c in entries]
    cases = 0
    worst = 0.
    for a, b, c in product(range(5), repeat=3):
        p = [4-a, b, c]
        endpoints = [max(0, 4-sum(p), sum(p)-8), 4-max(p)+min(p)]
        for direction, endpoint in zip((1, -1), endpoints):
            fit = linprog([direction*u for u in event], A_eq=matrix, b_eq=[4, a, b, c],
                          method="highs")
            if not fit.success:
                raise ArithmeticError(fit.message)
            worst = max(worst, abs(direction*float(fit.fun)-endpoint)/4)
            cases += 1
    return dict(flags=["frequency bounds"] if worst > 1e-10 else [],
                comparisons=cases, maximum_gap=worst)


def evaluate(part):
    if part == "tests":
        return separate()
    if int(part) >= len(STUDIES):
        return balanced.check(int(part)-len(STUDIES))
    key = STUDIES[int(part)]
    return dict(study=key, **replay(key))


def review(rows):
    runs = [rows[k] for k in PARTS[:len(STUDIES)]]
    controls = balanced.audit([rows[k] for k in PARTS[len(STUDIES):]])
    return dict(flags=[] if [r["study"] for r in runs] == list(STUDIES) else ["coverage"],
                balanced=controls,
                replays=len(runs), tests=sum(r["tests"] for r in runs),
                arms=sum(r["arms"] for r in runs), separate=rows["tests"])


if __name__ == "__main__":
    submit("verify", PARTS, ["balanced.py", "reproduce.py", "../reproduce.py",
                             *[f"relay{k}.json" for k in STUDIES]], evaluate, review)
