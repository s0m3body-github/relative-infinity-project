"""An error latch selects a local measurement before two isolated decisions."""
from fractions import Fraction as F
from itertools import product
from math import atan2, cos, pi, sin, sqrt
import numpy as np

BITS = (0, 1)
TABLES = tuple(product(BITS, repeat=4))
# For each local table keep the two counts over the equally likely right questions.
WINS = [tuple(sum((t[x] ^ t[2+y]) == x*y for y in BITS) for x in BITS) for t in TABLES]
Z = np.diag([1., -1.])
X = np.array([[0., 1.], [1., 0.]])
I = np.eye(2)


def channels(p):
    # Rows are joint weights P(report,x). Marginalize an inaccessible late copy.
    out = {"private": [(1-p, p)], "late": [(1-p, p)],
           "sometimes": [((1-p)/2, F(0)), (F(0), p/2), ((1-p)/2, p/2)]}
    for r in (F(1, 2), F(3, 5), F(3, 4), F(8, 9), F(1)):
        out[f"copy-{r}"] = [((1-p)*r, p*(1-r)), ((1-p)*(1-r), p*r)]
    return out


def classical(joint):
    best = replay = message = g = F(0)
    for a, b in joint:
        best += max(a*i+b*j for i, j in WINS)/2
        g += max(a, b)
        # Reuse a pair without any response to either question.
        replay += max(sum(w*((u ^ v) == x*y) for x, w in enumerate((a, b)) for y in BITS)
                      for u, v in product(BITS, repeat=2))/2
        # Release x to the second device. A shared mask keeps each answer fair.
        message += sum(w*((u ^ (u ^ (x & y))) == x*y) for x, w in enumerate((a, b))
                       for y, u in product(BITS, repeat=2))/4
    return dict(local=best, guess=g, replay=replay, message=message)


def born(p, v, reverse, t):
    rho = np.zeros((4, 4))
    rho[0, 0] = rho[3, 3] = .5
    rho[0, 3] = rho[3, 0] = float(v)/2
    values, residual = [], 0.
    for x, y in product(BITS, repeat=2):
        a = (Z, X)[x ^ reverse]
        b = cos(t)*Z*(-1 if y and reverse else 1)+sin(t)*X*(-1 if y and not reverse else 1)
        probs = np.array([[np.trace(rho@np.kron(I+i*a, I+j*b))/4 for j in (1, -1)]
                          for i in (1, -1)])
        residual = max(residual, -float(probs.min()), abs(probs.sum()-1.),
                       max(abs(probs.sum(axis=0)-.5)), max(abs(probs.sum(axis=1)-.5)))
        values.append(sum(probs[i, j] for i, j in product(BITS, repeat=2) if i ^ j == x*y))
    return float((1-p)*sum(values[:2])/2+p*sum(values[2:])/2), float(residual), values


def trial(p, v, reverse=False):
    a, b = (p, v*(1-p)) if reverse else (1-p, v*p)
    square = a*a+b*b
    aligned, e1, law = born(p, v, reverse, atan2(float(b), float(a)))
    fixed, e2, flat = born(p, v, reverse, pi/4)
    err = max(e1, e2, abs(aligned-(1+sqrt(square))/2), abs(fixed-(1+(a+b)/sqrt(2))/2))
    flags = ["joint probabilities"] if err > 1e-12 else []
    beats, fixed_beats, classes = {}, {}, {}
    for key, joint in channels(p).items():
        r = classical(joint)
        g = r["guess"]
        if (r["local"] != (1+g)/2 or r["message"] != 1 or r["replay"] != 1-p/2
                or (key.startswith("copy-") and g != max(p, 1-p, F(key[5:])))
                or (key == "sometimes" and g != (1+max(p, 1-p))/2)):
            flags.append(key)
        beats[key] = square > g*g
        fixed_beats[key] = (a+b)**2 > 2*g*g
        classes[key] = {k: str(w) for k, w in r.items()}
    return dict(p=str(p), v=str(v), reverse=reverse, aligned=aligned, fixed=fixed, residual=err,
                square=str(square), wins=law, fixed_wins=flat, beats=beats, fixed_beats=fixed_beats,
                local=classes, flags=flags)
