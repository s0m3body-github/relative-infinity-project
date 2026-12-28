"""Local controller comparison and independent replay of the held learner."""
import cmath
from fractions import Fraction as F
from itertools import product
import json
from random import Random

from . import control
from .batch import D, submit, tests

GRID = list(product((0, 1, 2, 3, 5), (F(0), F(1,8), F(1,2), F(1)),
                    (F(0), F(1,4), F(1,2), F(3,4), F(1))))
TRIALS = [f"a{i}" for i in range(len(GRID))]
CHECKS = [f"c{i}" for i in range(8)]


def replay(i):
    # Recreate the generated stream and train a second implementation with
    # complex-step differentiation through the entire signed loss.
    rows = json.loads((D/"selfread.json").read_text())["results"]
    worst = 0.
    flags = []
    for index in range(8*i, 8*i+8):
        prior = rows[f"s{index}"]
        stream = Random(7000+index)
        def example():
            a, b = [4*stream.random()-2 for _ in range(2)]
            return (a, b), int(a*prior["slope"]+b > 0)

        def output(p, x):
            return sum(p[j+2]*cmath.tanh(p[j]*x[j]) for j in (0, 1))

        w = [1.]*4
        held = [example() for _ in range(512)]
        hits = 0
        for _ in range(2048):
            x, y = example()
            hits += (output(w, x).real >= 0) == y
            new = []
            for j in range(4):
                probe = w.copy()
                probe[j] += 1e-18j
                z = output(probe, x)
                loss = cmath.log(1+cmath.exp((1-2*y)*z))
                new.append(max(.5, min(2., w[j]-loss.imag/(16e-18))))
            w = new
        test = sum((output(w, x).real >= 0) == y for x, y in held)
        worst = max(worst, max(abs(p-t) for p, t in zip(w, prior["weights"])))
        if test != prior["after"][0] or hits != prior["complete"] or worst > 1e-10:
            flags.append(index)
    return dict(flags=flags, residual=worst)


def evaluate(k):
    if k == "tests":
        return tests(*[__package__+".test_"+t for t in ("learner", "veto", "faces", "renew", "control")])
    i = int(k[1:])
    return replay(i) if k[0] == "c" else control.check(*GRID[i])


def review(rows):
    return dict(flags=[k for k, r in rows.items() if r["flags"]], tests=rows["tests"]["tests"],
                residual=max(rows[k]["residual"] for k in CHECKS), conditions=len(GRID),
                examples=[rows[k] for k in TRIALS if rows[k]["m"] == 3 and
                          rows[k]["error"] == 0])


if __name__ == "__main__":
    submit("agency-actuator", TRIALS+CHECKS,
           ["control-plan.md", "control.py", "learner.py", "veto.py", "renew.py", "faces.py",
            "selfread.json", "facets.json", "test_control.py", "test_learner.py",
            "test_veto.py", "test_renew.py", "test_faces.py"], evaluate, review)
