"""What a separate field monitor would have to measure in the six-rate experiment."""

import cmath
from math import hypot, sqrt

from . import closure, selection

TARGET = ("x", -1)
CHANNELS = tuple((axis, q) for axis in ("z", "x") for q in (1, 0, -1))


def monitored_rate(rows, amplitudes):
    """Normalize by independent local peak amplitudes, in any single common unit.

    Returned uncertainty uses the five rate fits only. The logarithmic derivatives
    can be contracted with a monitor covariance for simultaneous or correlated errors.
    """
    if set(amplitudes) != set(CHANNELS) or any(
        not (0 < a < float("inf")) for a in amplitudes.values()
    ):
        raise ValueError("Supply six finite positive local field amplitudes.")
    normalized, gradients = [], {}
    for row in rows:
        key = row["axis"], int(row["q"])
        if key == TARGET:
            continue
        a = amplitudes[key]
        f = float(row["effective_khz"])
        normalized.append(
            dict(row, effective_khz=f / a, fit_se_khz=float(row["fit_se_khz"]) / a)
        )
        sign = -1 if key[0] == "z" else 1
        gradients[key] = (
            sign
            * (amplitudes[TARGET] / a * f) ** 2
            / (6 * float(selection.weight(1, 1, key[1])))
        )
    f, se = closure.rate_closure(normalized)
    f, se = f * amplitudes[TARGET], se * amplitudes[TARGET]
    gradients = {k: v / f for k, v in gradients.items()}
    gradients[TARGET] = f
    return f, se, gradients


def report():
    rows = selection.readings()
    by_key = {(r["axis"], int(r["q"])): r for r in rows}
    total, errors = {}, {}
    for axis in ("z", "x"):

        def terms(q):
            r = by_key[axis, q]
            f, se = float(r["effective_khz"]), float(r["fit_se_khz"])
            w = float(selection.weight(1, 1, q))
            return f * f / w, 2 * f * se / w

        s, err = zip(*(terms(q) for q in (1, 0, -1)), strict=True)
        total[axis], errors[axis] = sum(s), hypot(*err)
    ratio = sqrt(total["x"] / total["z"])
    ratio_se = ratio / 2 * hypot(*(errors[a] / total[a] for a in ("x", "z")))
    print(
        f"Atom-inferred x/z amplitude ratio {ratio:.9f} ± {ratio_se:.9f}, power ratio {ratio**2:.9f}."
    )
    print(
        f"Maximum independent ratio SE for 1.96-SE separation from unity (centered at inferred value): "
        f"{sqrt(((ratio-1)/1.96)**2-ratio_se**2):.8f}"
    )

    def axis_amplitudes(g):
        return {k: g if k[0] == "x" else 1 for k in CHANNELS}

    for label, g in (
        ("fixed intensity", 1),
        ("published atomic Table I ratio", 7.906 / 7.814),
        ("from all six rates", ratio),
    ):
        f, se, gradient = monitored_rate(rows, axis_amplitudes(g))
        slope = sum(v for k, v in gradient.items() if k[0] == "x") / g
        print(f"{label}: {f:.7f} ± {se:.7f} kHz conditional, df/dg={slope:.6f} kHz")
    target = float(by_key[TARGET]["effective_khz"])
    for q in (1, 0):
        f = float(by_key["x", q]["effective_khz"])
        estimate = f * selection.response("x", -1) / selection.response("x", q)
        print(
            f"PE1 shape, x q={q} anchor: {estimate:.6f} kHz; signed residual {estimate-target:+.6f}"
        )
    # Published PE1 marginal errors, no joint covariance or coil-fit errors.
    params = [abs(b) for b in selection.FIELD] + [
        -cmath.phase(b) for b in selection.FIELD[:2]
    ]
    errors = (0.005, 0.004, 0.004, 0.004, 0.004)

    def shape_ratio(params):
        field = tuple(
            a * cmath.exp(-1j * p)
            for a, p in zip(params[:3], (*params[3:], 0), strict=True)
        )
        axis = selection.bias("x")
        return (
            sqrt(2)
            * selection.component(field, axis, 1)
            / selection.component(field, axis, 0)
        )

    contributions = []
    for j, se in enumerate(errors):
        hi, lo = params.copy(), params.copy()
        hi[j] += se / 50
        lo[j] -= se / 50
        contributions.append(25 * (shape_ratio(hi) - shape_ratio(lo)))
    fplus, fzero = (float(by_key["x", q]["effective_khz"]) for q in (1, 0))
    splus, szero = (float(by_key["x", q]["fit_se_khz"]) for q in (1, 0))
    r = fplus / fzero
    print(
        f"x plus/zero measured {r:.7f} ± {r*hypot(splus/fplus, szero/fzero):.7f}; "
        f"PE1 {shape_ratio(params):.7f}; PE1 parameter-only linearized SE "
        f"{hypot(*contributions):.7f} if independent, ≤{sum(map(abs,contributions)):.7f} for any correlation."
    )
    dx = sum(
        float(by_key["x", q]["resonance_se_khz"]) ** 2
        / float(selection.weight(1, 1, q))
        for q in (1, 0, -1)
    )
    gap = total["x"] - total["z"]
    print(
        f"Weighted x detuning squared at one quoted fit SE each: {dx:.4f} kHz²; "
        f"at least one x offset must reach {sqrt(gap/dx):.4f} times its quoted SE "
        "to explain the full gap by detuning."
    )


if __name__ == "__main__":
    report()
