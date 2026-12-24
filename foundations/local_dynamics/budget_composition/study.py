"""Finite witnesses for a speed budget on two independently evolving systems."""

import argparse
from fractions import Fraction as Q
from pathlib import Path

from gravity.static_fields.finite_gravity import rational
from foundations.local_dynamics.phase_carrier.study import table, save

HERE = Path(__file__).resolve().parent


def comparison(gap_a, gap_b, rate_a, rate_b, n, m):
    """Two-branch comparison. Gaps are E/h and rates are signed cycles/time."""
    x, y, p, q = map(rational, (gap_a, gap_b, rate_a, rate_b))
    if min(x, y) <= 0 or any(type(k) is not int or k < 1 for k in (n, m)):
        raise ValueError("Use positive gaps and positive integer copy counts")
    mismatch = n * x - m * y
    beat = n * p - m * q
    return dict(
        gap_a=x,
        gap_b=y,
        rate_a=p,
        rate_b=q,
        copies_a=n,
        copies_b=m,
        energy_difference_over_h=mismatch,
        beat=beat,
        orthogonal_time="never" if not beat else 1 / (2 * abs(beat)),
        both_single_bounds=(abs(p) <= x and abs(q) <= y),
        joint_bound=abs(beat) <= abs(mismatch),
        max_slope_difference_if_bounds_hold=2 * abs(mismatch) / (n * x),
    )


def spectral_rate(energy):
    e = rational(energy)
    if e < 0:
        raise ValueError("Measure energy from the ground level")
    return min(e, Q(1)) + max(e - 1, Q(0)) / 2


def run(out):
    out.mkdir(parents=True, exist_ok=True)
    rows = [
        comparison(3, 2, 3, Q(3, 2), 2, 3),
        comparison(3, 2, Q(3, 2), 1, 2, 3),
    ]
    x = Q(141421, 100000)
    for n in (1, 5, 12, 29, 70, 169):
        m = round(n * x)
        for a in (Q(1), Q(999, 1000)):
            rows.append(comparison(x, 1, a * x, 1, n, m))
    save(out / "copy_comparisons.csv", rows)
    # A single matched transition saturates while a higher spectator slows it.
    assert spectral_rate(1) - spectral_rate(0) == 1
    assert spectral_rate(2) - spectral_rate(1) == Q(1, 2)
    # Constant geometry reference, normal-observer speed and proper duration.
    lapse, v, f, elapsed = Q(3, 4), Q(3, 5), Q(3, 5), Q(5)
    g = 1 - lapse**2
    assert g + (1 - g) * v**2 + f**2 == 1
    clocks = []
    for a in (Q(1), Q(1, 2)):
        duration = f * elapsed
        cycles = a * 3 * duration
        clocks.append(
            dict(
                conversion=a,
                gravitational_term=g,
                v_over_c=v,
                elapsed_reference=elapsed,
                proper_duration=duration,
                signal_cycles=cycles,
                reference_cycles=a * duration,
                local_count_ratio=cycles / (a * duration),
            )
        )
    save(out / "clock_counts.csv", clocks)
    data = {r["preparation"]: r for r in table(HERE / "data/calcium_slopes.csv")}

    def reading(tag):
        row = data[tag]
        return Q(row["slope_Hz_per_V_per_mm2"]), Q(row["quoted_error"])

    product, u = reading("product")
    entangled, w = reading("entangled")
    save(
        out / "calcium_comparison.csv",
        [
            dict(
                prediction_from_entangled=entangled,
                observed_product=product,
                predicted_minus_observed=entangled - product,
                observed_ratio=product / entangled,
                difference_sd_min=abs(u - w),
                difference_sd_max=u + w,
                independent_variance=u * u + w * w,
                ratio_low_one_error_rectangle=(product - u) / (entangled + w),
                ratio_high_one_error_rectangle=(product + u) / (entangled - w),
            )
        ],
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=Path("build/budget-composition"))
    run(parser.parse_args().out)
