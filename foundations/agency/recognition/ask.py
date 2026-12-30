"""An offline policy using only local returns and earned credits on training runs."""
from collections import defaultdict
from fractions import Fraction as F
from itertools import product
import json
import numpy as np
from .returning import readings

AGAIN = 2
PRICE = F(1, 8)
# Orientation, action and imitation for each of two slots, unrelated source for a cut.
TAPES = np.array(list(product((0, 1), repeat=7)), dtype=np.int64)


def observe(tapes, slot, condition):
    h = tapes[:, 0]
    sent, imitation = tapes[:, 1+2*slot:3+2*slot].T
    if condition == "copy" or (condition == "preview_second" and slot == 1):
        imitation = sent
    left, right = readings(sent, tapes[:, 5+slot], imitation, h, condition == "cut",
                           10 if condition == "longer" else 4)
    memory = sent*0 if condition == "erase" else sent
    return list(zip(memory.tolist(), left.tolist(), right.tolist()))


def reward(tapes, decisions, condition):
    # The environment pays after commitment. Only this credit enters training.
    destination = tapes[:, 0] ^ int(condition == "swap")
    return [int(s == i) for s, i in zip(destination, decisions, strict=True)]


def choose(records, credits):
    totals = defaultdict(lambda: [0]*len(credits))
    for key, payments in zip(records, zip(*credits, strict=True), strict=True):
        for i, payment in enumerate(payments):
            totals[key][i] += payment
    return {k: max(range(len(t)), key=t.__getitem__) for k, t in totals.items()}


def fit(price=PRICE, condition="adaptive"):
    first = observe(TAPES, 0, condition)
    second = list(zip(first, observe(TAPES, 1, condition)))
    # Forced training trials cover every final action on each history.
    credits = [reward(TAPES, [side]*len(first), condition) for side in (0, 1)]
    last = choose(second, credits)
    later = [credits[last[key]][i]-price for i, key in enumerate(second)]
    return choose(first, [*credits, later]), last


def test(policy, condition):
    initial, final = policy
    first = observe(TAPES, 0, condition)
    decisions = [initial.get(key, 0) for key in first]
    if condition == "always":
        decisions = [AGAIN]*len(first)
    pending = [i for i, action in enumerate(decisions) if action == AGAIN]
    if pending:
        for i, obs in zip(pending, observe(TAPES[pending], 1, condition), strict=True):
            decisions[i] = final.get((first[i], obs), 0)
    success = F(sum(reward(TAPES, decisions, condition)), len(first))
    extra = F(len(pending), len(first))
    return dict(success=str(success), extra=str(extra), net=str(success-PRICE*extra))


def experiment():
    adaptive = fit()
    outcomes = {k: test(adaptive, k) for k in (
        "adaptive", "always", "preview_second", "copy", "cut", "swap", "longer")}
    outcomes["erase"] = test(fit(condition="erase"), "erase")
    outcomes["never"] = test(fit(F(1)), "never")
    return outcomes


if __name__ == "__main__":
    print(json.dumps(experiment(), indent=2))
