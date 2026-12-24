"""Finite local swap preparations for the frozen black-hole shadow transfer."""

import sys
from math import sqrt
import numpy as np
from .parallel_reductions import parents
from .science import evidence, verdict


def defect_change(left, a, b, right):
    """Change in the number of equal-neighbour edges for the central swap."""
    return int(left == b) + int(right == a) - int(left == a) - int(right == b)


def chain(n, q, seed, dispersed, sweeps, reach=1, cooling=0):
    np.random.seed(seed)
    state = np.arange(n) % 2 if dispersed else np.arange(n) // (n // 2)
    if dispersed:
        np.random.shuffle(state)
    defects = sum_same = 0
    for i in range(n):
        defects += int(state[i] == state[(i + 1) % n])
    out = np.empty(len(sweeps), dtype=np.int64)
    attempts = 0
    for k in range(len(sweeps)):
        while attempts < n * sweeps[k]:
            i = np.random.randint(n)
            hop = 2 if reach == 2 and attempts % 2 else 1
            j = (i + hop) % n
            delta = defect_change(
                state[(i - 1) % n], state[i], state[j], state[(j + 1) % n]
            )
            u = np.random.random()
            penalty = q
            if cooling and attempts < n * cooling:
                penalty = 1 + (q - 1) * attempts / (n * cooling)
            if delta <= 0 or u < penalty * penalty:
                state[i], state[j] = state[j], state[i]
                defects += delta
            attempts += 1
        out[k] = defects // 2
    for i in range(n):
        sum_same += int(state[i] == state[(i + 1) % n])
    if defects != sum_same or state.sum() != n // 2:
        raise ArithmeticError("Lost a bond or changed the number of gated sites")
    return out


def interval(k, n):
    p = k / n
    z = 1.959963984540054
    den = 1 + z * z / n
    mid = (p + z * z / (2 * n)) / den
    w = z * sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / den
    return [max(0.0, mid - w), min(1.0, mid + w)]


def study(n, penalty, protocol=None):
    from numba import njit
    from numba.extending import register_jitable
    from fractions import Fraction

    register_jitable(defect_change)
    simulate = njit(chain)
    packets, hashes = parents("ordered-shadow")
    if len(packets) != 1 or packets[0][0] != {"sites": str(n)}:
        raise ValueError("Require the matching optical transfer")
    optical = packets[0][1]["ordered-shadow.json"]
    q = float(Fraction(penalty))
    bands = [optical["bounds"][k] for k in ("VLTI", "Keck", "M87/combined")]
    lo = max(x[0] for x in bands)
    hi = min(x[1] for x in bands)
    permitted = []
    for k, _, a, b in optical["classes"]:
        if lo <= a <= b <= hi:
            permitted.append(k)
        elif not (b < lo or a > hi):
            raise ArithmeticError("Ambiguous shadow bound")
    sweeps = np.array([0, 1, 4, 16, 64, 256, 1024])
    samples = 512
    reach, cooling = 1, 0
    seed = 310031
    if protocol is not None:
        reach, cooling = {
            "local": (1, 0),
            "reach-two": (2, 0),
            "cool": (1, 1024),
            "cool-reach-two": (2, 1024),
        }[protocol]
        sweeps = np.array([0, 256, 1024, 4096, 16384])
        samples = 128
        seed = 410031
    data = {}
    for name in ("dispersed", "segregated"):
        values = np.array(
            [
                simulate(n, q, seed + s, name == "dispersed", sweeps, reach, cooling)
                for s in range(samples)
            ]
        )
        success = np.isin(values, permitted).sum(axis=0)
        data[name] = [
            dict(
                sweeps=int(t),
                count=int(c),
                interval95=interval(int(c), samples),
                mean_equal_bond_fraction=float(values[:, i].mean() * 2 / n),
            )
            for i, (t, c) in enumerate(zip(sweeps, success))
        ]
    return dict(
        sites=n,
        q=penalty,
        chains=samples,
        first_seed=seed,
        **(
            dict(protocol=protocol, reach=reach, cooling_sweeps=cooling)
            if protocol
            else {}
        ),
        allowed_defect_pairs=permitted,
        inputs=hashes,
        equilibrium_fraction=optical["cases"][penalty]["joint_layout_fraction"],
        preparations=data,
    )


if __name__ == "__main__":
    evidence("shadow-relaxation", study(int(sys.argv[1]), *sys.argv[2:]))
    verdict("diagnostic")
