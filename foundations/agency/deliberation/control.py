"""Identify the effective actuator with one local probe and use one line next time."""
from collections import Counter
from fractions import Fraction as F
from itertools import product

from . import learner

W = (1.,)*4


def address(stored, seen, reverse):
    """The controller gets exactly the retained bit (if any) and the received order."""
    return seen ^ (1 if stored is None else stored) ^ int(reverse)


def first(order, connection, program, u):
    view = learner.step(W, learner.ANCHOR, order)
    report = view.report
    flip = (program >> report) & 1
    lines = (learner.direct(view, order), report ^ flip)
    return learner.choose(lines[connection], 0, u)


def intervene(weights, order, connection, u, selected):
    """The switch is part of the plant. Only the addressed line is changed."""
    view = learner.step(weights, learner.ANCHOR, order)
    lines = [learner.direct(view, order), view.report]
    for k in selected:
        lines[k] ^= 1
    return learner.choose(lines[connection], 0, u)


def supply(p):
    return ((0, 1-p), (1, p))


def check(m, e, s):
    q = 1-F(1, 2**m) if m else F(1)
    reverse = (1-2*e)*(1-2*s) < 0
    flags = set()
    observations = []
    effects = Counter()
    # Enumerating raw tapes and grouping them permits one shared proposal per
    # matched pair. This grouping uses only the raw tape, never a setting.
    words = product((0, 1), repeat=m)
    tape = Counter(int(any(word)) if m else 1 for word in words)
    if F(tape[1], 2**m) != q:
        flags.add("raw replay")
    cases = product(range(2), range(2), supply(q), supply(e), supply(s),
                    supply(q), range(2))
    for order, initial, (u, a), (fault, b), (change, c), (next_u, d), donor in cases:
        mass = a*b*c*d/8
        if not mass:
            continue
        view = learner.step(W, learner.ANCHOR, order)
        w = learner.learn(W, learner.ANCHOR, view, 1)
        later = initial ^ change
        for program in range(4):
            new = first(order, initial, program, u)
            seen = new ^ fault
            observations.append((program, view.report, seen, donor, later, mass))
            if program not in (2, 3):
                continue
            # The address is committed before the next cue. The erased case
            # cannot consult the probe program's output or the next order.
            chosen = address(view.report if program == 3 else None, seen, reverse)
            baseline = intervene(w, new, later, next_u, ())
            switched = intervene(w, new, later, next_u, (chosen,))
            both = intervene(w, new, later, next_u, (0, 1))
            if (baseline ^ switched) != (next_u & (chosen == later)):
                flags.add("action")
            key = "live" if program == 3 else "erased"
            effects[key] += mass*(baseline ^ switched)
            effects[key+"-id"] += mass*(chosen == later)
            if program == 3:
                effects["both"] += mass*(baseline ^ both)

    def best(programs, port, width):
        # Exhaust the truth tables on each available record.
        scores = []
        for program in programs:
            hist = Counter()
            for f, r, a, donor, t, weight in observations:
                if f == program:
                    hist[port(r, a, donor), t] += weight
            for table in range(1 << width):
                scores.append(sum(weight for (k, t), weight in hist.items()
                                  if (table >> k) & 1 == t))
        return max(scores)

    full = lambda r, a, donor: 2*r+a
    erased = lambda r, a, donor: a
    borrowed = lambda r, a, donor: 2*donor+a
    all_maps = range(4)
    found = dict(remember=best(all_maps, full, 4), erase=best(all_maps, erased, 2),
                 always_erase=best([3], erased, 2), donor=best([3], borrowed, 4),
                 donor_adapt=best(all_maps, borrowed, 4),
                 late=best(all_maps, lambda r, a, donor: r, 2),
                 no_probe=best([0], full, 4), effect=effects["live"],
                 erase_effect=effects["erased"], both=effects["both"])
    strength = q*abs((1-2*e)*(1-2*s))
    half = F(1, 2)
    high, low = half+strength/2, half+strength/4
    expected = dict(remember=high, erase=low, always_erase=half, donor=half,
                    donor_adapt=low, late=half, no_probe=half, effect=q*high,
                    erase_effect=q*low, both=q)
    if effects["live-id"] != high or effects["erased-id"] != low:
        flags.add("installed controller")
    flags.update(k for k in found if found[k] != expected[k])
    return dict(m=m, error=float(e), change=float(s), flags=sorted(flags),
                **{k: float(v) for k, v in found.items()})
