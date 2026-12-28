"""A terminal memory assay and learned effects of anonymous pulse types."""
from dataclasses import dataclass
from itertools import product
import numpy as np

STATES = ((2,3),(3,3),(4,3),(5,3),(6,3),(7,3),(4,5),(5,5))
SIZES = (32,256,4096)
REPEATS = 32


def survive(state, paid, pulse, loss, age):
    """Deduct command first. A dead cell cannot return a stored mark."""
    energy, memory = state
    energy -= paid
    if energy <= 0 or memory <= 0:
        return False
    energy = np.minimum(8, energy + 3*(pulse == 0))
    memory = np.minimum(8, memory + 3*(pulse == 1))
    for _ in range(2):
        energy = np.maximum(0, energy-1)
        memory = np.maximum(0, memory-1)
    return (energy > loss) & (memory > age)


def separate(state, paid, pulse, loss, age):
    """Independent capacity inequalities for the scorer."""
    e,m = state
    return (e > paid and m > 0 and min(8,e-paid+3*(1-pulse)) > 2+loss
            and min(8,m+3*pulse) > 2+age)


def true_value(state, paid, pulse):
    return sum(a*b*separate(state, paid, pulse, l, k)
               for l,a in ((0,.75),(2,.25)) for k,b in ((0,.25),(1,.75)))


def bank(n, rng, state, action, pulse):
    """A fresh cell per exposure. Return or silence is the only teaching signal."""
    loss = 2*(rng.integers(4, size=n) == 0)
    age = (rng.integers(4, size=n) != 0).astype(int)
    return survive(state, int(action != 0), pulse, loss, age)


def deck(n, rng):
    return rng.permutation(np.arange(n) % 2)


def outputs(n, rng, side, action):
    if not action or side == 2:
        return deck(n, rng)
    return np.full(n, (action-1)^side, dtype=int)


@dataclass(frozen=True)
class Calibration:
    needs: dict
    routes: np.ndarray
    code: int
    original: int
    port: int
    alignment: int
    cells: int
    silence: int


def apparatus(n, seed):
    rng = np.random.default_rng(9000+seed)
    original, code, port = (seed >> i & 1 for i in range(3))
    # Neither reader is told what a pulse does. Compare indications on the
    # same two reference pulses. A failed polarity alignment is tested below.
    ref = deck(2,rng)
    mark, route = ref ^ code, ref ^ port
    alignment = int(mark[0] ^ route[0])
    assert np.all((mark ^ route) == alignment)
    needs, silence, cells = {}, 0, 0
    for state in STATES:
        totals = np.zeros((2,2))
        sums = np.zeros((2,2))
        for action in (0, 1, 2):
            pulse = outputs(n,rng,original,action)
            record = pulse ^ code
            returned = bank(n,rng,state,action,pulse)
            paid = int(action != 0)
            totals[paid] += np.bincount(record,minlength=2)
            sums[paid] += np.bincount(record,weights=returned,minlength=2)
            silence += n-int(returned.sum())
            cells += n
        needs[state] = sums/totals

    routes = np.zeros((3,3,2))
    for setting, action in product(range(3), repeat=2):
        pulse = outputs(n,rng,setting,action)
        read = (pulse ^ port) ^ alignment
        # The cell at full reserves has no informative viability signal.
        if not bank(n,rng,(8,8),action,pulse).all():
            raise ValueError("unsafe routing calibration")
        routes[setting,action] = np.bincount(read,minlength=2)/n
        cells += n
    return Calibration(needs, routes, code, original, port, alignment, cells, silence)


def select(values, frequencies, available=(0,1,2)):
    # The learner sees the current reserve row and aligned pulse counts.
    # Action zero is passive. Ties use the first address.
    scores = (values[[0,1,1]]*frequencies).sum(axis=1)
    return max(available, key=scores.__getitem__)


def transfer(n, seed):
    app = apparatus(n,seed)
    choices = {}
    counts = dict(cross=0, habit=0, need=0, port=0, both=0, reversed=0,
                  delayed=0, paid=0, disconnected=0, unavailable=0)
    live, donor = [], []
    for need, changed in product(range(2),repeat=2):
        state = ((2,3),(5,3))[need]
        other = ((5,3),(2,3))[need]
        setting = app.original ^ changed
        desired = 1+(setting ^ need)  # evaluator only
        table = app.needs[state]
        route = app.routes[setting]
        actual = select(table, route)
        choices[f"{need}{changed}"] = actual
        rival = select(table, app.routes[app.original])
        interventions = dict(cross=actual, habit=rival, need=select(app.needs[other],route),
                             port=select(table,app.routes[1-setting]),
                             both=select(app.needs[other],app.routes[1-setting]),
                             reversed=select(table,route[:,::-1]),
                             delayed=select(table,app.routes[2]))
        for key, action in interventions.items():
            counts[key] += int(action == desired)
        counts["paid"] += int(actual != 0)
        disconnected = select(table,app.routes[2])
        counts["disconnected"] += int(disconnected != 0)
        counts["unavailable"] += int(select(table,route,(0,)) != 0)
        # Compare actual (possibly wrong) choices on the full disturbance law.
        passive = sum(true_value(state,0,o) for o in (0,1))/2
        live.append(true_value(state,1,(actual-1)^setting) if actual else passive)
        donor.append(sum(true_value(state,int(bool(disconnected)),o) for o in (0,1))/2)
    return dict(n=n, seed=seed, original=app.original, code=app.code, sensor=app.port,
                counts=counts, choices=choices, live=live, donor=donor, cells=app.cells,
                silence=app.silence, held=choices["11"]==1+app.original,
                flags=["blocked"] if counts["unavailable"] else [])
