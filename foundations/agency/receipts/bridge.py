"""One intervening supply round. Keep early fatalities and lost receipts separate."""
from collections import defaultdict
from fractions import Fraction as F
from functools import lru_cache

from ..lifetime.forward import visible
from ..lifetime.cell import WAIT, D
from ..preservation.reserves import BENEFIT, ADMIT
from .contacts import H
from .use import task


@lru_cache(None)
def transit(a, fee):
    """Prepay, then use an independent supply pulse and the original shocks."""
    e, m = a
    if e <= fee:
        return {}
    result = defaultdict(F)
    for direction in (0, 1):
        energy = min(8, e-fee+6*(1-direction))-2
        reserve = min(8, m+6*direction)-2
        for drain, x in ((0, 3), (2, 1)):
            for age, y in ((0, 1), (1, 3)):
                if energy > drain and reserve > age:
                    result[energy-drain, reserve-age] += F(x*y, 32)
    raw = visible(6, e-fee, m, 0, 14, (-1, 0, 0, WAIT))
    if result != {z: F(n, D) for z, n in raw.items()}:
        raise ArithmeticError("bridge")
    return dict(result)


STATION = sum(transit((6, 6), 2).values())


@lru_cache(None)
def after(a, h, p, copy, trusted, w):
    result = [F(0)]*8
    for z, prob in transit(a, 0).items():
        v = task(z, h, p, copy, trusted, w)
        raw = (*v["prior"], *v["learn"], v["redraw"], v["known"])
        for i, x in enumerate(raw):
            result[i] += prob*x
    return tuple(result)


def lifetime(a, h, p, copy, trusted, w, fee):
    args = h, p, copy, trusted, w
    skip = after(a, *args)[:3]
    paid = (a[0]-fee, a[1])
    v = after(paid, *args)
    pres = sum(transit(a, fee).values())
    learn = tuple(v[i]+STATION*(v[i+3]-v[i]) for i in range(3))
    redraw = v[0]+STATION*(v[6]-v[0])
    if not redraw <= v[0] <= learn[0] <= v[7] or v[0] > skip[0]:
        raise ArithmeticError("debit")
    return dict(skip=skip, matched=v[0], learn=learn, redraw=redraw, revealed=v[7],
                early_death=1-pres, silent=pres*(1-STATION), received=pres*STATION,
                funded=a[0]>fee, early_debit=min(fee, a[0])+2, success=H+ADMIT**2*BENEFIT*learn[0],
                improvement=ADMIT**2*BENEFIT*(learn[0]-skip[0]))
