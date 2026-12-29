"""Fresh tests versus repeated storage of one raw result."""
from fractions import Fraction as F
from itertools import product
from math import prod

from ..calibration.reset import readings, HALF, B
from ..calibration.policy import REST
from ..reliance.channel import EVENT, CORRECT
from .route import relay


def sensor(mode, sense, preset=False):
    return tuple(tuple(F(row[s], REST) for _, row in readings(mode, sense, preset))
                 for s in range(3))


def channels(law, fair, u, count, shared):
    """I samples the contact once, R redraws its sign before contact and copies once."""
    i, r = {}, {}
    indices = range(len(law))
    for word in product(indices, repeat=count):
        fixed = word[0]
        if len(set(word)) == 1:
            r[word] = u*law[fixed]+(1-u)*fair[fixed]
        else:
            r[word] = F(0)
        value = sum(weight*prod(u*(y == x)+(1-u)*fair[y] for y in word)
                    for x, weight in enumerate(law))
        i[word] = shared*r[word]+(1-shared)*value
    return i, r


def coincidence(m, u, count):
    """No disagreement, averaged over one raw symbol from m."""
    return sum(v*(u+(1-u)*v)**count+(1-v)*((1-u)*v)**count for v in m)


def binary_best(m, u, count, shared):
    """Same deterministic reduction at each write. Quotient by swapping labels."""
    possible = {}
    for pattern in product((0, 1), repeat=len(m)-1):
        mass = sum(a*b for a, b in zip(pattern, m[1:]))
        failure = coincidence((mass, 1-mass), u, count)
        possible[(0,)+pattern] = HALF*(1+(1-shared)*(1-failure))
    key = max(possible, key=possible.get)
    return possible[key], key


def experiment(mode, u, count, shared):
    """Return conditional diagnosis and delivery at the same two-slot deadline."""
    m = sensor(mode, 0)[2]
    fault = (1-shared)*(1-coincidence(m, u, count))
    best = (1+fault)/2
    for sense in (0, 1):
        physical = sensor(mode, sense)
        if physical != sensor(mode, sense, True) or physical[2] != m:
            raise ArithmeticError("contact")
        for raw in physical:
            i, r = channels(raw, m, u, count, shared)
            if sum(i.values()) != 1 or sum(r.values()) != 1:
                raise ArithmeticError("mass")
            optimal = sum(max(i[k], r[k]) for k in i)/2
            mismatch = sum(v for k, v in i.items() if len(set(k)) > 1)
            if optimal != (1+mismatch)/2 or (raw == m and optimal != best):
                raise ArithmeticError("lost decision")
            one, other = channels(raw, m, u, 1, shared)
            if one != other or any(sum(v for k, v in i.items() if k[:1] == x) != y
                                   for x, y in one.items()):
                raise ArithmeticError("marginal")
    # Two distinct fired contacts. The fresh sign refresh is temporary in R.
    # Average the common underlying sign after both conditional observations.
    def fresh(fault_index, direction, next_move):
        first = sensor(mode, direction)
        weights = {}
        for tag, mass in enumerate((F(1, 4), F(1, 4), HALF)):
            for (s,), x in channels(first[tag], m, u, 1, shared)[fault_index].items():
                later = sensor(mode, next_move[s])
                for (j,), y in channels(later[tag], m, u, 1, shared)[fault_index].items():
                    weights[s, j] = weights.get((s, j), 0)+mass*x*y
        return weights
    for direction in (0, 1):
        for plan in product((0, 1), repeat=len(m)):
            left = fresh(0, direction, plan)
            right = fresh(1, direction, plan)
            if left != right or sum(left.values()) != 1:
                raise ArithmeticError("two contacts")
    # One idle then one observed contact or two consecutive contacts.
    miss = relay(u, "I", "E")
    def delivered(accuracy):
        return EVENT*B**2*(accuracy*CORRECT+(1-accuracy)*miss)
    baseline = delivered(HALF)
    value = delivered(best)
    binary, mask = binary_best(m, u, count, shared)
    return dict(diagnosis=best, fresh=HALF, mismatch=fault, binary=binary, mask=mask,
                value=value, gain=value-baseline, setup=1-baseline/value,
                extra_loads=1, copies=count, letters=[y for y, _ in readings(mode)])
