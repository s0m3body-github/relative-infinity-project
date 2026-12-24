"""Exact curvature of three energy expectations along one prepared history."""

from fractions import Fraction
from math import comb
from gravity.quantum_exchange.triangle.registers import transitions


def source_derivatives(n, kind="fixed", order=3):
    """Time u=2pi*(1 MHz)*t, energy unit h*(1 MHz), relative phase +pi/2."""
    cap = 2 * n

    def apply(v, part):
        out = {}
        for state, w in v.items():
            s, a, b = state
            if part in ("bare", "total"):
                out[state] = out.get(state, 0) + 35 * (a + b + (s == 3) - cap) * w
            for counter, name in ((False, "resonant"), (True, "counter")):
                if part not in (name, "total"):
                    continue
                for dest in transitions(state, cap, counter=counter):
                    out[dest] = out.get(dest, 0) + 2 * w
        return {v: w for v, w in out.items() if w}

    if kind not in ("fixed", "locked") or n < 1:
        raise ValueError("Invalid packet")
    real, imag = {}, {}
    for a in range(1, cap):
        for b in [cap - a] if kind == "fixed" else range(1, cap):
            w = min(a, cap - a) * (1 if kind == "fixed" else min(b, cap - b))
            k = (a if kind == "fixed" else -b) % 4
            (real if k % 2 == 0 else imag)[1, a, b] = w if k < 2 else -w
    norm = sum(x * x for v in (real, imag) for x in v.values())
    # The kth derivative of the state at zero is (-i H)^k psi.
    history = [(real, imag)]
    for _ in range(order):
        real, imag = apply(imag, "total"), {
            s: -w for s, w in apply(real, "total").items()
        }
        history.append((real, imag))

    def dot(x, y):
        return sum(v * y.get(k, 0) for k, v in x.items())

    result = {}
    for part in ("bare", "resonant", "counter"):
        obs = [(apply(r, part), apply(i, part)) for r, i in history]
        for k in range(1, order + 1):
            total = 0
            for l in range(k + 1):
                r, i = history[l]
                ro, io = obs[k - l]
                total += comb(k, l) * (dot(r, ro) + dot(i, io))
            result[k, part] = Fraction(total, norm)
    for k in range(1, order + 1):
        assert sum(result[k, p] for p in ("bare", "resonant", "counter")) == 0
    return result


if __name__ == "__main__":
    for kind, n in (("fixed", 24), ("fixed", 128), ("locked", 24)):
        v = source_derivatives(n, kind)
        det = v[2, "bare"] * v[3, "resonant"] - v[3, "bare"] * v[2, "resonant"]
        print(
            kind, n, [(k, v[k, "bare"], v[k, "resonant"]) for k in (2, 3)], "det =", det
        )
        assert det
