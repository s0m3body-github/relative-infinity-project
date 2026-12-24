"""One proper-rate rule, with separate optical and particle readouts."""

import sys
import math
from itertools import product
from rip_queue.science import evidence, verdict

C = 299792458.0
LAWS = ("proper", "quadratic", "absent", "floor")
# Figure 2 of Chou et al. Centre and error-cap half-widths in source pixels.
# Inset for the first three. Main axes for the other four. No point appears twice.
PIXELS = (
    (951, 143.5, 5, 13),
    (1113, 214, 11, 27),
    (1318, 298, 21, 27),
    (605.5, 292.5, 20.5, 6.5),
    (803.5, 396, 30.5, 7),
    (1005, 538, 40, 7),
    (1182.5, 729.5, 49, 7),
)


def reading(pred, y, sd):
    return dict(
        observed=y,
        sigma=sd,
        predicted=pred,
        signed=pred - y,
        z=(pred - y) / sd,
        **{"pass": abs(pred - y) <= 2 * sd}
    )


def rate(law, b):
    if law == "absent":
        return 1.0
    if law == "quadratic":
        return 1 - b * b / 2
    exact = math.sqrt((1 - b) * (1 + b))
    if law == "proper":
        return exact
    if law == "floor":
        return max(0.05, exact)
    raise ValueError(law)


def lithium(law, rho):
    # Botermann et al. Table I, MHz. Parallel excites transition 1.
    p, a, r, s = 777210326.98, 384225534.98, 546455143.0, 546474960.7
    # Ratio fixes the velocity class independent of any common clock factor.
    beta = (p * s - a * r) / (p * s + a * r)
    pred = rate(law, beta) / rate("proper", beta)
    measured = math.sqrt(p * a / (r * s))
    x, y = 1.25 / p, 1.6 / a
    sigma = (
        0.5
        * measured
        * math.sqrt(x * x + y * y + 2 * rho * x * y + (0.43 / r) ** 2 + (0.43 / s) ** 2)
    )
    result = reading((pred - 1) * 1e9, (measured - 1) * 1e9, sigma * 1e9)
    # A second representation, conditional on the parallel laser only. No extra vote.
    lo, hi = 0.0, 0.9
    for _ in range(60):
        b = (hi + lo) / 2
        if r * rate(law, b) / (1 - b) < p:
            lo = b
        else:
            hi = b
    pred_a = s * rate(law, hi) / (1 + hi)
    return dict(
        result,
        beta=beta,
        measured_ppb=result["observed"],
        prediction_ppb=result["predicted"],
        sigma_ppb=result["sigma"],
        rho=rho,
        parallel_beta=hi,
        antiparallel_MHz=pred_a,
        signed_MHz=pred_a - a,
    )


def motion(law, pad):
    points = []

    # Stable weak-speed limit. Largest omitted harmonic term is below 2e-29 fractionally.
    def shift(v):
        return 0.0 if law == "absent" else -0.5 * (v / C) ** 2 * 1e15

    lower, upper = 0.0, math.inf
    for j, (x, y, dx, dy) in enumerate(PIXELS):
        x0, y0, sx, sy = (
            (926.0, 137.0, 45.6, 371.0) if j < 3 else (205.5, 176.5, 26.96, 75.1)
        )
        v = (x - x0) / sx
        width = (dx + pad) / sx
        obs = (y0 - y) / sy
        err = (2 * dy + pad) / sy
        v0, v1 = max(0.0, v - width), v + width
        lo, hi = shift(v1), shift(v0)
        points.append(
            dict(
                reading(shift(v), obs, dy / sy),
                rms=v,
                speed_range=[v0, v1],
                shift_range=[lo, hi],
                supported=lo <= obs + err and hi >= obs - err,
            )
        )
        # Sensitivity only. All central speeds share one unknown multiplicative scale.
        lower = max(
            lower, math.sqrt(max(0.0, -2 * (obs + err) * 1e-15)) * C / v, v0 / v
        )
        upper = min(
            upper, math.sqrt(max(0.0, -2 * (obs - err) * 1e-15)) * C / v, v1 / v
        )
    return dict(
        points=points,
        all_supported=all(x["supported"] for x in points),
        common_speed_scale=(
            [lower, upper] if law != "absent" and lower <= upper else None
        ),
    )


def run(law, pad, rho):
    li = lithium(law, rho)
    al = motion(law, pad)
    # Retain gravity even in the counterfactual kinematic controls.
    lift = reading(math.expm1(9.8 * 0.33 / C**2) * 1e17, 4.1, 1.6)
    gamma = 29.33
    b = math.sqrt(1 - 1 / gamma**2)
    ratio = rate("proper", b) / rate(law, b)
    # Published gamma-reduced lifetime avoids rounding gamma in the primary score.
    mu = reading(2.19711 * ratio, 2.1966, math.hypot(0.002, 0.00008 * ratio))
    mu["rounded_boost_ring_us"] = reading(
        2.19711 / rate(law, b), 64.419, math.hypot(0.058, 0.00008 / rate(law, b))
    )
    # Published proper-time reconstruction is conditional on standard kinematics.
    # No energy spectrum fit for changed rates. Charged and neutral reuse the combined sample.
    kaon = {}
    if law == "proper":
        for key, (t, stat, syst) in dict(
            combined=(89.598, 0.048, 0.051),
            charged=(89.592, 0.052, 0.054),
            neutral=(89.626, 0.129, 0.100),
        ).items():
            kaon[key] = reading(89.562, t, math.hypot(0.029, 0.043, stat, syst))
    return dict(
        law=law,
        pad=pad,
        rho=rho,
        lithium=li,
        motion=al,
        lift=lift,
        muon=mu,
        kaon=kaon,
        passes=li["pass"]
        and al["all_supported"]
        and lift["pass"]
        and mu["pass"]
        and all(z["pass"] for z in kaon.values()),
        complete=bool(kaon),
    )


def suite(law):
    return dict(
        law=law,
        primary=run(law, 0, 0),
        sensitivity=[
            run(law, p, r)
            for p, r in product((0, 2), (-0.5, 0, 0.5))
            if (p, r) != (0, 0)
        ],
    )


def join(packets):
    results = {}
    for p, f in packets:
        a = f["clocks.json"]
        if p != {"law": a["law"]} or a["law"] in results:
            raise ValueError("Mixed clock tests")
        results[a["law"]] = a
    if set(results) != set(LAWS):
        raise ValueError("Missing clock test")
    return dict(tests=results, shared_SR=results["proper"]["primary"]["passes"])


def main(action, *args):
    if action == "clock":
        evidence("clocks", suite(*args))
        verdict("diagnostic")
    elif action == "score":
        from rip_queue.parallel_reductions import parents

        packets, hashes = parents("grsr-clock")
        out = join(packets)
        evidence("relativity", dict(out, inputs=hashes))
        verdict("pass" if out["shared_SR"] else "gap")
    else:
        raise ValueError(action)


if __name__ == "__main__":
    main(*sys.argv[1:])
