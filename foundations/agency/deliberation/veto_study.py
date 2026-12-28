"""Cross the learner, physical proposal mechanism and separated quantum source."""
import cmath
from fractions import Fraction as F
from itertools import product
from random import Random

from . import learner, veto as lab
from .batch import submit, tests

PARAMS = list(product(lab.MODES, (0, 1, 2, 3, 5), (F(0), F(1, 100), F(1, 2))))
PROBES = [f"v{i}" for i in range(len(PARAMS))]
DEPTHS = [1, 2, 3, 4, 5, 6, 8, 10, 12, 16, 32, 64, 128, 256, 512, 1024, 2048, 4096]
HORIZONS = [f"h{n}" for n in DEPTHS]
GRADIENTS = [f"g{i}" for i in range(8)]


def gradient(seed):
    rng = Random(31000+seed)
    worst = 0.
    h = 1e-18
    for _ in range(512):
        x = tuple(rng.uniform(-2, 2) for _ in range(2))
        w = tuple(rng.uniform(.5, 2.) for _ in range(4))
        for y in range(2):
            updated = learner.learn(w, x, learner.step(w, x, seed % 2), y)
            for i in range(4):
                a, b, c, d = (v+1j*h*(k == i) for k, v in enumerate(w))
                z = c*cmath.tanh(a*x[0]) + d*cmath.tanh(b*x[1])
                loss = cmath.log(1+cmath.exp((1-2*y)*z))
                target = max(.5, min(2., w[i]-learner.RATE*loss.imag/h))
                worst = max(worst, abs(target-updated[i]))
    return dict(residual=worst, entries=512*2*4, flags=["gradient"] if worst > 1e-13 else [])


def evaluate(k):
    if k == "tests":
        return tests(__package__+".test_learner", __package__+".test_veto")
    i = int(k[1:])
    if k[0] == "g":
        return gradient(i)
    if k[0] == "h":
        return lab.horizon(i)
    mode, m, e = PARAMS[i]
    trials = [lab.verify(m, e, v, mode, h) for v in (0, F(1, 2), F(7, 8), 1)
              for h in (1, 2, 3, 4, 8, 16)]
    return dict(mode=mode, m=m, error=float(e), cases=len(trials), sample=trials[-6:],
                residual=max(r["residual"] for r in trials), pair=max(r["pair"] for r in trials),
                outside=sum(r["outside"] for r in trials), flags=[r for r in trials if r["flags"]])


def review(rows):
    probes = [rows[k] for k in PROBES]
    flags = [k for k, r in rows.items() if r["flags"]]
    selected = {r["mode"]: r["sample"][0] for r in probes if r["m"] == 3 and not r["error"]}
    if any(selected[k]["shift"] for k in ("bypass", "wire", "cut", "donor", "late")):
        flags.append("missing isolation")
    if any(selected[k]["score"] != selected["live"]["score"] for k in ("wire", "bypass")):
        flags.append("counterfeit")
    return dict(tests=rows["tests"]["tests"], selected=selected, flags=flags,
                gradients=sum(rows[k]["entries"] for k in GRADIENTS),
                gradient_error=max(rows[k]["residual"] for k in GRADIENTS),
                trials=sum(r["cases"] for r in probes), outside=sum(r["outside"] for r in probes),
                residual=max(r["residual"] for r in probes), pair=max(r["pair"] for r in probes),
                retention=[rows[k] for k in HORIZONS])


if __name__ == "__main__":
    submit("agency-veto", PROBES + HORIZONS + GRADIENTS,
           ["learner.py", "test_learner.py", "veto.py", "test_veto.py", "issued/gradient-test.txt"],
           evaluate, review)
