"""Learn from receipts, then evaluate the frozen contracts on the full law."""
from fractions import Fraction as F
from functools import lru_cache
from itertools import product

import numpy as np

from ..deliberation import learner
from .price import values


def ports():
    # Build the plant's local truth tables from the two actual calculations.
    report, work = (np.zeros((2,)*4, dtype=int) for _ in range(2))
    for (r, t, f, u), _ in np.ndenumerate(report):
        for cue, table in ((learner.ANCHOR, report), ((1.,1.), work)):
            w = (1.,)*4
            view = learner.step(w, cue, r)
            lines = [learner.direct(view, r), view.report]
            lines[1 if table is report else f] ^= f if table is report else 1
            table[r,t,f,u] = learner.choose(lines[t], 0, u)
    return report, work


REPORT, DEPOSIT = ports()
PRICES = (1., .4, .25)


class Plant:
    """A cohort of independent episodes, replayed for competing programs."""
    def __init__(self, rng, n):
        self.report = rng.integers(2, size=n)
        self._switch = rng.integers(2, size=n)
        self._gates = (rng.integers(8, size=(9,n)) > 0).astype(int)

    def signal(self, operation):
        return REPORT[self.report, self._switch, operation, self._gates[0]]

    def receipts(self, program, initial):
        address, stored = initial % 2, initial//2
        for gate in self._gates[1:]:
            hit = DEPOSIT[0, self._switch, address, gate]
            yield hit
            if program is not None:
                address = (program >> (address + 2*hit + 4*stored)) & 1
                stored = stored | hit


def train_service(plant):
    # All programs start a series from the same uninformative state.
    programs = np.arange(256)[:, None]
    income = sum(y.sum(axis=-1) for y in plant.receipts(programs, 0))
    return int(np.argmax(income))


def train_bank(plant, program):
    """Learn from complete ordinary episodes. Store counts only, without trial matches."""
    returns = np.array([np.cumsum(list(plant.receipts(program, i)), axis=0)
                        for i in range(4 if program is not None else 2)])
    base = returns[:2].mean(axis=-1)
    paid = np.zeros((2,2,2,len(returns),8))
    for r, op in product(range(2), repeat=2):
        observed = plant.signal(op)
        for action in (0, 1):
            # Weight by the joint empirical mass so unseen signals cost zero.
            present = (plant.report == r) & (observed == action)
            paid[r,op,action] = returns[:,:,present].sum(axis=-1)/len(present)
    return base, paid


def commit(bank, h):
    """Budgeting by measured remaining deposits. No switch, gate rate or inverse law."""
    base, paid = (x[..., h-1] for x in bank)
    skip = int(np.argmax(base))
    options = paid.max(axis=-1).sum(axis=-1)
    ops = options.argmax(axis=1).tolist()
    decoder = [paid[r, op].argmax(axis=-1).tolist() for r,op in enumerate(ops)]
    return skip, ops, decoder, float(options.max(axis=1).sum()-base[skip])


# The rest is external evaluation after training. The deployed cells never call it.
@lru_cache(None)
def service(program, line, initial):
    dist = {initial: 1.}
    earned = []
    for _ in range(8):
        new = {}
        total = earned[-1] if earned else 0.
        for state, p in dist.items():
            address, stored = state%2, state//2
            for gate, weight in ((0,1/8), (1,7/8)):
                hit = int(DEPOSIT[0,line,address,gate])
                mass = p*weight
                total += mass*hit
                if program is None:
                    child = state
                else:
                    decision = (program >> (address+2*hit+4*stored)) & 1
                    child = decision+2*(stored | hit)
                new[child] = new.get(child, 0.)+mass
        dist = new
        earned.append(total)
    return earned


def expected(program, initial):
    return [(x+y)/2 for x,y in zip(service(program, 0, initial), service(program, 1, initial))]


def paid_value(program, h, ops, decoder, broken):
    gross = 0.
    # Donor preserves the report-conditioned law of the movement, with an
    # independent switch. Lost report preserves the real action and probe.
    for r,t,other,u in product(range(2), repeat=4):
        seen = int(REPORT[r,other if broken == "donor" else t,ops[r],u])
        picked = decoder[other if broken == "forget" else r][seen]
        gross += service(program, t, picked)[h-1]*(7 if u else 1)/64
    return gross


def evaluate(n, seed):
    rng = np.random.default_rng(seed)
    code = train_service(Plant(rng,n))
    calibration = Plant(rng,n)
    contracts, flags, policies = [], [], []
    for program, mode in ((None,"fixed"), (code,"adaptive")):
        bank = train_bank(calibration, program)
        for h in range(1,9):
            skip, ops, decoder, limit = commit(bank, h)
            never = expected(program, skip)[h-1]
            always, donor, forget = [paid_value(program,h,ops,decoder,control)
                                     for control in ("intact", "donor", "forget")]
            base, paid, gain = map(float, values(F(7,8), h, h if program is None else 1))
            if never > base+1e-12 or always > paid+1e-12:
                flags.append([mode,h])
            policies.append(dict(mode=mode, h=h, skip=skip, flip=ops, decoder=decoder,
                                 threshold=limit, never=never, paid=always, donor=donor,
                                 forget=forget, base=base, optimal_paid=paid))
            for cost in PRICES:
                buy = limit > cost
                actual = always-cost if buy else never
                best = max(base, paid-cost)
                contracts.append(dict(mode=mode, h=h, cost=cost, buy=buy,
                                      correct=buy == (gain > cost), net=actual,
                                      tie=limit == cost, regret=best-actual))
    return dict(n=n, seed=seed, code=code, policies=policies, contracts=contracts, flags=flags)
