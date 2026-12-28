"""Online training with a local comparator and two sequential evidence arrivals."""
from itertools import product
from math import exp, log1p, tanh
from random import Random
from typing import NamedTuple

ANCHOR = (2., -1/16)
REVERSE = (1/16, -2.)
RATE = 1/16


class Reading(NamedTuple):
    feature: tuple
    logit: float
    first: int
    final: int
    report: int


def step(w, x, order):
    """The comparator only sees two class ports."""
    h = [0., 0.]

    def receive(k):
        h[k] = tanh(w[k]*x[k])
        return w[k+2]*h[k]

    z = receive(order)
    first = int(z >= 0)
    z += receive(1-order)
    final = int(z >= 0)
    return Reading(tuple(h), z, first, final, first ^ final)


def learn(w, x, view, target):
    """Projected backpropagation of binary cross-entropy after both arrivals."""
    dz = 1/(1+exp(-view.logit)) - target
    h = view.feature
    gradient = [w[k+2]*(1-h[k]**2)*x[k] for k in range(2)] + list(h)
    return tuple(min(2., max(.5, p-RATE*dz*d)) for p, d in zip(w, gradient))


def direct(view, order):
    """A second path with its own order tap. All weights positive."""
    return int(view.feature[order] >= 0) ^ view.final


def choose(report, goal, proposal):
    return (report ^ goal) & proposal


def cues(rng, n, slope):
    for _ in range(n):
        x = tuple(rng.uniform(-2, 2) for _ in range(2))
        yield x, int(slope*x[0] + x[1] > 0)


def score(w, held):
    hits, loss = 0, 0.
    for x, y in held:
        view = step(w, x, 0)
        hits += (view.final == y)
        loss += log1p(exp(view.logit)) - y*view.logit
    return hits, loss/len(held)


def cohort(seed):
    # The donor has the same training stream, independent proposal and routing tapes.
    slope = (1/3, 1/2, 2, 3)[seed % 4]
    goal = (seed//4) % 2
    m = (1, 2, 3, 5)[(seed//8) % 4]
    rng, raw, other = (Random(k+seed) for k in (7000, 14000, 21000))
    held = list(cues(rng, 512, slope))
    modes = ("live", "bypass", "opposite", "raw", "donor", "borrow", "cut", "invert")
    initial = (1.,)*4
    before = score(initial, held)
    w = dict.fromkeys(modes, initial)
    route = dict.fromkeys(modes, seed % 2)
    route["donor"] = other.getrandbits(1)
    route["opposite"] ^= 1
    flags = set()
    n = 2048
    raw_tape = [int(raw.getrandbits(m) != 0) for _ in range(n)]
    raw.seed(14000+seed)
    route_diff = dict.fromkeys(modes, 0)
    provisional = revisions = intervention = gate_changes = early_hits = late_hits = 0
    for j, (x, y) in enumerate(cues(rng, n, slope)):
        views = {k: step(w[k], x, route[k]) for k in modes}
        live = views["live"]
        early_hits += live.first == y
        late_hits += live.final == y
        provisional += live.first != views["opposite"].first
        revisions += live.report
        for k, view in views.items():
            w[k] = learn(w[k], x, view, y)
            route_diff[k] += route[k] != route["live"]
            if (live.logit, live.final, w["live"]) != (view.logit, view.final, w[k]):
                flags.add("completed computation changed")
        u = int(raw.getrandbits(m) != 0)
        d = int(other.getrandbits(m) != 0)
        after = choose(1-live.report, goal, u)
        baseline = choose(live.report, goal, u)
        intervention += after != baseline

        def sensitivity(bit):
            return choose(bit, goal, 1) ^ choose(bit, goal, 0)
        gate_changes += sensitivity(live.report) != sensitivity(1-live.report)
        route = dict(live=baseline, opposite=1-baseline,
                     raw=choose(views["raw"].report, goal, raw_tape[j]),
                     bypass=choose(direct(views["bypass"], route["bypass"]), goal, u),
                     donor=choose(views["donor"].report, goal, d),
                     borrow=choose(views["donor"].report, goal, u), cut=0,
                     invert=choose(views["invert"].report, 1-goal, u))
        if route["bypass"] != baseline or route["raw"] != baseline:
            flags.add("ordinary imitation")
    if not (provisional and gate_changes == n and intervention == sum(raw_tape)):
        flags.add("intervention")
    return dict(seed=seed, slope=slope, goal=goal, m=m, rounds=n, held=len(held),
                before=before, after=score(w["live"], held), early=early_hits,
                complete=late_hits, deadline_changes=provisional, revisions=revisions,
                flips=intervention, sensitive=gate_changes, route_diff=route_diff,
                weights=w["live"], flags=sorted(flags))


def histories(depth, goal):
    """Replace each report in turn and let the next choices evolve."""
    counts = [0]*depth
    flags = set()
    for order, *proposals in product((0, 1), repeat=depth+1):
        for cue, orientation in ((ANCHOR, 0), (REVERSE, 1), ((1., 1.), None)):
            weights = (1.,)*4
            base = sham = order
            interventions = []
            for t, u in enumerate(proposals):
                view = step(weights, cue, base)
                prediction = 0 if orientation is None else base ^ orientation
                if view.report != prediction or view.final != (orientation != 1):
                    flags.add("conflict calibration")
                sham_view = step(weights, cue, sham)
                sham = choose(direct(sham_view, sham), goal, u)
                base = choose(view.report, goal, u)
                if sham != base:
                    flags.add("bypass path")
                interventions = [choose(step(weights, cue, a).report, goal, u)
                                 for a in interventions] + [choose(1-view.report, goal, u)]
                for k, changed in enumerate(interventions):
                    predicted = all(proposals[k:t+1]) and (k == t or orientation is not None)
                    if (base != changed) != predicted:
                        flags.add("causal return")
                    if orientation == 0:
                        counts[t-k] += base != changed
                weights = learn(weights, cue, view, int(orientation != 1))
    theory = [(depth-k)*2**(depth-k) for k in range(depth)]
    if counts != theory:
        flags.add("all interventions")
    return dict(flags=sorted(flags), depth=depth, goal=goal, paths=3*2**(depth+1),
                flipped_by_lag=counts)
