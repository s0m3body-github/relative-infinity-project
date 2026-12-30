"""Direct supporting-line and side-channel checks, without the optimizer."""
from fractions import Fraction as F
from functools import lru_cache
from math import comb

from .probe import budget
from ..finite.blind import base


def lower(weights, slope):
    # For one particular set of k changes, count masks covering it.
    blind = [sum(w*F(comb(32-k, j-k)*7**(j-k), comb(32, j)*8**j)
                 for j, w in weights.items() if j >= k) for k in range(33)]
    if sum(comb(32, k)*b for k, b in enumerate(blind)) != 1:
        raise ArithmeticError("mask law")

    @lru_cache(None)
    def support(t, k, d):
        if t == 32:
            return max(0, slope*F(3**d, 4**(k+d))-blind[k])
        return max(support(t+1, k, d), support(t+1, k+1, d)+support(t+1, k, d+1))

    answer = max(F(0), slope*F(99, 100)-support(0, 0, 0))
    support.cache_clear()
    return answer


def check(row):
    designs = dict(optimum={int(j): F(w) for j, w in row["weights"].items()},
                   fair={13: F(1, 2), 14: F(1, 2)}, thirteen={13: 1}, fourteen={14: 1})
    floors = {key: lower(w, F(row["slope"])) for key, w in designs.items()}
    if floors["optimum"] != F(row["exact"]):
        raise ArithmeticError("supporting line")
    out = {}
    for key, p in floors.items():
        n = budget(p) if p else None
        out[key] = dict(exact=str(p), floor=float(p), trials=n,
                        power29=float(1-(1-p)**29), power28=float(1-(1-p)**28))
    # If an extra mode flag arrives, reverse the type on the active flag alone.
    err = base(25)
    if not (err < floors["optimum"] and 1-err >= F(99, 100)):
        raise ArithmeticError("missing side-channel control")
    out["mode_flag"] = dict(blind=float(err), active=float(1-err))
    return out
