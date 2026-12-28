"""Spend from the same physical supply that is at risk during the next action."""
from functools import lru_cache
from itertools import product

import numpy as np

from . import reserves as lab
from .policy import REPORT

CHALLENGE = ((3,3),(5,3),(7,3),(5,5))


def exposure(app, n, seed, donor):
    """Estimate the movement and pulse frequencies in the fully supplied chamber."""
    rng = np.random.default_rng(seed+60000)
    report = lab.deck(n,rng)
    selector = rng.integers(2, size=n)
    other = rng.integers(2, size=n)
    gate = (rng.integers(8, size=n) > 0).astype(int)
    return_line = other if donor else selector
    passive = lab.deck(n,rng)
    bank = np.zeros((2,2,2,3,2))
    skip = np.zeros((3,2))
    for action in (0,1,2):
        pulse = passive if not action else (action-1)^selector^app.original
        sensed = pulse ^ app.port ^ app.alignment
        skip[action] = np.bincount(sensed,minlength=2)/n
        for f in (0,1):
            motion = REPORT[report,return_line,f,gate]
            np.add.at(bank,(report,f,motion,action,sensed),1/n)
        # Repeated prepared cells with the same hidden conditions allow
        # comparison across commands. No trial identity enters the counts.
        for paid in (False,True,True):
            if not lab.bank(n,rng,(8-int(paid),8),action,pulse).all():
                raise ValueError("calibration affected by depletion")
    return skip, bank


def controller(needs, learned, state, misalign=False):
    """Only anonymous reserve rows and arrays of earlier sensory counts."""
    skip, bank = learned
    if misalign:
        bank, skip = bank[...,::-1], skip[...,::-1]
    direct = (needs[state][[0,1,1]]*skip).sum(axis=-1)
    after = needs[(state[0]-1,state[1])][[0,1,1]]
    value = (after*bank).sum(axis=-1)
    options = value.max(axis=-1).sum(axis=-1)
    first = options.argmax(axis=1).tolist()
    chosen = [value[r,f].argmax(axis=-1).tolist() for r, f in enumerate(first)]
    return dict(skip=int(np.argmax(direct)), first=first, chosen=chosen,
                buy=bool(options.max(axis=1).sum() > direct.max()))


def actual(state, side, action, selector, price):
    reduced = (state[0]-price,state[1])
    if not action:
        return sum(lab.true_value(reduced,0,o) for o in (0,1))/2
    return lab.true_value(reduced,1,(action-1)^selector^side)


@lru_cache(None)
def law(state, side, mode):
    """External scorer. Sum over hidden wiring, reports, fresh proposal and donor."""
    paid = np.zeros((2,2,2,3))
    skip = np.zeros(3)
    for r,t,u,other in product(range(2),repeat=4):
        mass = (7 if u else 1)/64
        for a in range(3):
            skip[a] += mass*actual(state,side,a,t,0)
            for f in range(2):
                response = u & (r ^ (f & (other if mode == "donor" else t)))
                paid[r,f,response,a] += mass*actual(state,side,a,t,1)
    return skip, paid


def value_of(paid, first, chosen):
    return sum(paid[r,f,y,chosen[r][y]] for r,f in enumerate(first) for y in range(2))


@lru_cache(None)
def examiner(state, side):
    skip, direct = law(state,side,"live")
    _, donor = law(state,side,"donor")
    def enumerate_all(table):
        return max(value_of(table, f, (a[:2],a[2:]))
                   for f in product(range(2), repeat=2)
                   for a in product(range(3), repeat=4))
    paid = enumerate_all(direct)
    return dict(best=float(max(paid,max(skip))), wait=float(max(skip)), paid=float(paid),
                paid_donor=float(enumerate_all(donor)))


def play(state, side, rule, mode):
    skip, paid = law(state,side,mode)
    if not rule["buy"]:
        return float(skip[rule["skip"]])
    decode = rule["chosen"]
    if mode == "borrow":
        # Probe depends on the real report even when storage is replaced.
        return float(sum(paid[r,rule["first"][r],y,decode[other][y]]/2
                         for r,other,y in product(range(2),repeat=3)))
    return float(value_of(paid,rule["first"],decode))


def trial(n,seed):
    app = lab.apparatus(n,seed)
    live, donor = [exposure(app,n,seed,d) for d in (False,True)]
    conditions, flags = [], []
    for state in CHALLENGE:
        oracle = examiner(state,app.original)
        rule = controller(app.needs,live,state)
        severed = controller(app.needs,donor,state)
        reverse = controller(app.needs,live,state,True)
        score = play(state,app.original,rule,"live")
        other = play(state,app.original,severed,"donor")
        if score > oracle["best"] or other > max(oracle["wait"],oracle["paid_donor"]):
            flags.append(state)
        conditions.append(dict(state=state, rule=rule, score=score, reference=oracle,
                               donor_buy=severed["buy"], donor_trained=other,
                               donor_held=play(state,app.original,rule,"donor"),
                               borrowed=play(state,app.original,rule,"borrow"),
                               reversed=play(state,app.original,reverse,"live")))
    return dict(n=n,seed=seed,conditions=conditions,flags=flags,cells=app.cells+18*n)
