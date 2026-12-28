"""Retention versus the effect of replacing later inputs, under specified access."""
from collections import Counter
from fractions import Fraction as F
from itertools import permutations, product
import json
from pathlib import Path

import numpy as np

from . import faces, learner, veto

PRIOR = Path(__file__).with_name("facets.json")


def private(indices):
    # Enumerate eight rows indexed by outcome, first private bit, last private bit.
    rows = np.array(list(product((1, -1), repeat=8)), dtype=np.int64).reshape(256, 2, 4)
    offset = rows.sum(axis=(1, 2))
    gain = (rows[:, 0]-rows[:, 1]).sum(axis=1)
    # P(change) in units of 1/32 from ordered pairs of independent tapes.
    risk = (rows[..., None] != rows[:, :, None, :]).sum(axis=(1, 2, 3))
    last = 4*(rows[:, :, ::2] != rows[:, :, 1::2]).sum(axis=(1, 2))
    norm = 64-4*risk
    flags = []
    if (last > risk).any() or (offset**2+gain**2 != norm).any():
        flags.append("resampling")
    peak = games = outside = equal = renewed = maxrisk = 0
    for i in indices:
        # M in units of 1/1024, symmetric setting distribution, ideal visibility.
        m = abs(2*gain[i]*np.outer(gain, gain)-offset[i]*np.outer(offset, offset))
        slack = 4*norm[i]*np.outer(norm, norm)-m*m
        if slack.min() < 0:
            flags.append("private upper bound")
        total = risk[i]+np.add.outer(risk, risk)
        peak = max(peak, int(m.max()))
        games += m.size
        outside += int((m > 512).sum())
        equal += int((slack == 0).sum())
        renewed += int(((slack == 0) & (total > 0) & (m > 0)).sum())
        maxrisk = max(maxrisk, int(np.where(m > 512, total, 0).max()))
    return dict(flags=flags, programs=games, outside=outside, equality=equal,
                renewed=renewed, peak=peak, max_mean_numerator=maxrisk)


def bernstein(c, lo, hi):
    """Cubic control values on a rational interval."""
    def value(x):
        return c[0]+x*(c[1]+x*(c[2]+x*c[3]))

    def slope(x):
        return c[1]+x*(2*c[2]+3*x*c[3])

    third = (hi-lo)/3
    return [value(lo), value(lo)+third*slope(lo), value(hi)-third*slope(hi), value(hi)]


def proof():
    audit = json.loads(PRIOR.read_text())["audit"]
    normals = audit["supports"]
    bounds = {faces.primitive(faces.bound(n)) for n in normals if faces.bound(n)[4] < 0}
    positive = (1, -3, 3, -1, -1)
    mermin = (1, 0, 0, 1, -2)
    if not {positive, mermin} <= bounds:
        raise ValueError("the two claimed supporting planes are absent")
    flags, checked = [], []
    for side, lo, hi in ((mermin, F(0), F(1, 4)), (positive, F(1, 4), F(1))):
        for other in sorted(bounds-{positive, mermin}):
            difference = [other[i]*(-side[4])+side[i]*other[4] for i in range(4)]
            vals = bernstein(difference, lo, hi)
            checked.append([str(x) for x in vals])
            if min(vals) < 0:
                flags.append([lo.numerator, other])
    return dict(flags=flags, polynomials=len(checked), coordinates=checked)


def mixture(index):
    """Expand each certificate to all four raw contexts and eight outputs."""
    entries = json.loads(PRIOR.read_text())["results"][f"m{index}"]["mixtures"]
    flags = []
    for j, weights in entries.items():
        s, d = F(int(j), 128), F(weights.get(str(len(faces.POINTS)), "0"))
        local = Counter()
        for k, w in weights.items():
            if int(k) == len(faces.POINTS):
                continue
            table = next(t for t in faces.TABLES if faces.orbit(t) == faces.POINTS[int(k)])
            for perm in permutations(range(3)):
                for setting in veto.SETTINGS:
                    bits = tuple(int(table[2*perm[i]+x] < 0) for i, x in enumerate(setting))
                    local[setting, bits] += F(w)/6
        for setting, bits in product(veto.SETTINGS, veto.TRIPLES):
            expected = F(1)
            for x in bits:
                expected *= 1+(-1)**x*s
            expected += (-1)**(sum(setting)//2+sum(bits))*d
            if 8*local[setting, bits] != expected:
                flags.append(j)
    return dict(flags=flags, targets=len(entries))


def strategies():
    """Compare local setting responses and local postprocessing of the first outcome."""
    flags = []
    local, perfect, overrides, saturated = 0, 0, 0, 0
    for table in faces.TABLES:
        total = sum((-1)**(sum(x)//2)*table[x[0]]*table[2+x[1]]*table[4+x[2]]
                    for x in veto.SETTINGS)
        local = max(local, abs(total))
        fixed = any(table[2*i] == table[2*i+1] for i in range(3))
        overrides += fixed
        score = 0
        for x, answers in product(veto.SETTINGS, veto.TRIPLES):
            target = (-1)**(sum(x)//2)
            if (-1)**sum(answers) == target:
                a, b, c = answers
                score += target*table[a]*table[2+b]*table[4+c]
        perfect += abs(score) == 16
        saturated += fixed and abs(score) == 8
        if 8*fixed > 16-abs(score) or ((abs(score) == 16) == fixed):
            flags.append("override")
    if local != 2 or not saturated:
        flags.append("extremes")
    # Site zero is told setting one. It infers setting two from the promise.
    for x in veto.SETTINGS:
        parity = (x[0]+x[1]+(x[0]^x[1]))//2
        support = {(a ^ parity, b, c) for a, b, c in veto.SETTINGS}
        if support != {b for b in veto.TRIPLES if sum(b) % 2 == sum(x)//2}:
            flags.append("message")
    return dict(flags=flags, local=local/4, leaked=1., perfect=perfect,
                overrides=overrides, saturated=saturated)


def masks(h):
    """Transition matrices include every route, setting and joint mask, without sampling."""
    triples = veto.TRIPLES
    sources = {"same": ((0, 0, 0),), "even": veto.SETTINGS, "private": triples,
               "odd": tuple(t for t in triples if sum(t) % 2)}
    flags, results = [], {}
    ideal = np.array([[int(sum(t) % 2 == sum(x)//2)/4 for t in triples]
                      for x in veto.SETTINGS])
    for name, masks in sources.items():
        for path, flip in (("live", 0), ("live", 1), ("live", 3), ("bypass", 1)):
            weights = (1.,)*4
            channel = np.eye(8)
            for t in range(h):
                a, b = [learner.step(weights, learner.ANCHOR, k) for k in range(2)]
                new = [learner.learn(weights, learner.ANCHOR, view, 1) for view in (a, b)]
                if new[0] != new[1]:
                    flags.append("training differs")
                weights = new[0]
                kernel = np.zeros((8, 8))
                for i, route in enumerate(triples):
                    marks = []
                    for j, r in enumerate(route):
                        view = (a, b)[r]
                        read = view.report ^ (((flip >> j) & 1) if t == 0 else 0)
                        marks.append(learner.direct(view, r) if path == "bypass" else read)
                    for mask in masks:
                        out = tuple(bit ^ y for bit, y in zip(marks, mask))
                        kernel[i, triples.index(out)] += 1/len(masks)
                channel = channel @ kernel
            score = float(np.array([1, -1, -1, -1]) @ ideal @ channel @ veto.SIGNS/4)
            p = channel @ np.array(triples)
            r = float((2*p*(1-p)).mean())
            expected = (0 if name == "private" else
                        (-1)**((name == "odd")*h + (path == "live" and flip == 1)))
            if score != expected or r != (0 if name == "same" else .5):
                flags.append([name, path, flip])
            results[f"{name}-{path}-{flip}"] = [score, r]
    return dict(flags=flags, depth=h, results=results)
