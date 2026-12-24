"""Reproduce the angular controls, timing bound and cross-energy counterexample."""

import argparse
from cmath import phase
from fractions import Fraction
import json
from math import comb, degrees, fsum, pi, sin, tan
from pathlib import Path

from ... import readout, records
from .. import experiment, mixture
from ..channel_transfer import compact, measurements, phases, study, transfer
from . import exchange, heldout, primary


def derivative_bound(curve, left, right):
    """Lower Bernstein bound on the derivative numerator in the half-angle chart."""
    a, b, c, d, e = map(Fraction, curve.coefficients)
    derivative = (b, 2 * c - 4 * a, 3 * d - 3 * b, 4 * e - 2 * c, -d)
    q = [
        sum(
            derivative[j] * comb(j, i) * left ** (j - i) * (right - left) ** i
            for j in range(i, 5)
        )
        for i in range(5)
    ]
    return float(
        min(
            sum(q[i] * Fraction(comb(k, i), comb(4, i)) for i in range(k + 1))
            for k in range(5)
        )
    )


def rational_reading(curve, x):
    return (
        sum(Fraction(v) * x**k for k, v in enumerate(curve.coefficients))
        / (1 + x * x) ** 2
    )


def reference_passing_conflict():
    """Two absolute counts whose own calibrated references pass, including the primary widths."""
    path = transfer.TARGET
    r50, r54 = map(readout.archive, (heldout.TARGET, path))
    o = next(r for r in heldout.observations() if r["angle_deg"] == 67)
    m = next(r for r in primary.points("summed") if r.angle == 100)
    cv50 = transfer.curve(
        r50, 50, 67, "excitation", exchange.directions(heldout.TARGET, "outside")
    )
    cv54 = transfer.curve(
        r54, 54.4, 100, "excitation", exchange.directions(path, "outside")
    )
    g50, g54 = compact.orbital_angle(r50, 1, 50), compact.orbital_angle(r54, 1, 54.4)
    cal = exchange.training(path, "outside")[0]
    left, right = Fraction(-15, 100), Fraction(26, 100)
    for curve, scale in ((cv50, g50), (cv54, g54)):
        if not (
            left < tan(cal["lower"] * scale / 2) < tan(cal["upper"] * scale / 2) < right
            and derivative_bound(curve, left, right) > 0
        ):
            raise ArithmeticError(
                "The plotted-bar domain needs a new increasing-branch certificate"
            )
    cut = Fraction(1, 125)
    t50, t54 = (cut * Fraction(scale) / 2 for scale in (g50, g54))
    floor50 = rational_reading(cv50, t50)
    ceil54 = rational_reading(cv54, t54 / (1 - t54 * t54 / 2))
    edge = m.observed - m.two_sd
    if not (floor50 > Fraction(o["wide_high"]) and ceil54 < Fraction(edge)):
        raise ArithmeticError(
            "The two absolute counts no longer exclude a common strength"
        )
    return dict(
        alpha100_cut=float(cut),
        cross50_floor_at_cut=float(floor50),
        cross50_widest_upper=o["wide_high"],
        cross54_ceiling_at_cut=float(ceil54),
        cross54_lower_edge=edge,
        alpha100_max_50_widest=cv50.inverse(o["wide_high"]) / g50,
        alpha100_min_54_sum=cv54.inverse(edge) / g54,
        standard_inside_even_with_trace_and_pixel_shifts=o["tight_low"]
        <= o["standard_interval"][0]
        and o["standard_interval"][1] <= o["tight_high"],
        standard_inside_printed_54_band=abs(m.reference - m.observed) <= m.two_sd,
    )


def energy_conflict():
    path = transfer.TARGET
    c = exchange.training(path, "outside")[0]
    r50, r54 = map(readout.archive, (heldout.TARGET, path))
    o = next(r for r in heldout.observations() if r["angle_deg"] == 107)
    old = next(
        r
        for r in records.rows(measurements.HERE / "orbitals.csv")
        if r["angle_deg"] == "20"
    )
    cv50 = transfer.curve(
        r50, 50, 107, "excitation", exchange.directions(heldout.TARGET, "outside")
    )
    cv54 = transfer.curve(r54, 54.4, 20, "two_p", exchange.directions(path, "outside"))
    scale50, scale54 = compact.orbital_angle(r50, 1, 50), compact.orbital_angle(
        r54, 1, 54.4
    )
    left, right = Fraction(-15, 100), Fraction(26, 100)
    for scale in (scale50, scale54):
        if not left < tan(c["lower"] * scale / 2) < tan(c["upper"] * scale / 2) < right:
            raise ValueError("Calibration range exceeds the derivative certificate")
    bounds = [derivative_bound(curve, left, right) for curve in (cv50, cv54)]
    if min(bounds) <= 0:
        raise ArithmeticError(
            "The projection is not certified increasing on this range"
        )
    # A rational cut proves disjointness without trusting floating-point inversions.
    # For 0<t<1, t <= tan(t) <= t/(1-t*t/2). Evaluate each increasing
    # response on the unfavorable side using the archived binary coefficients.
    cut = Fraction(1, 250)

    t50, t54 = (cut * Fraction(scale) / 2 for scale in (scale50, scale54))
    min50 = rational_reading(cv50, t50)
    max54 = rational_reading(cv54, t54 / (1 - t54 * t54 / 2))
    edge54 = Fraction(old["p"]) - 2 * Fraction(old["p_se"])
    if not (min50 > Fraction(o["wide_high"]) and max54 < edge54):
        raise ArithmeticError("The rational cut no longer separates these measurements")
    low54 = cv54.inverse(float(old["p"]) - 2 * float(old["p_se"]))
    source54 = next(
        r
        for r in records.rows(heldout.HERE / "data/williams1981_counts.csv")
        if r["angle_deg"] == "20"
    )
    one_width54 = cv54.inverse(float(source54["p"]) - float(source54["p_2sd"]))
    high50 = cv50.inverse(2 * o["upper"] - o["observed"])
    widest50 = cv50.inverse(o["wide_high"])
    ranges = []
    all50 = list(heldout.observations())
    for r in all50:
        cv = transfer.curve(
            r50,
            50,
            r["angle_deg"],
            "excitation",
            exchange.directions(heldout.TARGET, "outside"),
        )
        ranges.append(
            [cv.inverse(2 * r[k] - r["observed"]) / scale50 for k in ("lower", "upper")]
        )
    return dict(
        alpha100_one_bar=[c["lower"], c["upper"]],
        tan_half_angle_chart=[float(left), float(right)],
        derivative_lower_bounds=bounds,
        rational_cut_alpha100=float(cut),
        cross50_lower_at_cut=float(min50),
        cross50_widest_upper=o["wide_high"],
        cross54_upper_at_cut=float(max54),
        cross54_lower_edge=float(edge54),
        alpha100_max_50=high50 / scale50,
        alpha100_max_50_widest=widest50 / scale50,
        alpha100_min_54p=low54 / scale54,
        alpha100_min_54p_at_printed_two_sd=one_width54 / scale54,
        largest_ratio_at_printed_two_sd_widest=widest50 / one_width54,
        upper_angle50=high50,
        upper_angle50_widest=widest50,
        lower_angle54p=low54,
        largest_nonnegative_energy_ratio=high50 / low54,
        largest_nonnegative_energy_ratio_widest=widest50 / low54,
        proposed_energy_ratio=scale50 / scale54,
        alpha100_intersection_50_on_increasing_branches=[
            max(a for a, b in ranges),
            min(b for a, b in ranges),
        ],
        zero_return_50_within=sum(
            abs(
                mixture.signed_error(
                    readout.intensities(r50, 50, r["angle_deg"])["excitation"], r
                )
            )
            <= 2
            for r in all50
        ),
    )


def timing_bounds():
    path = transfer.TARGET
    r = readout.archive(path)
    m = exchange.model(path, "outside")
    alpha = compact.orbital_angle(
        r, exchange.training(path, "outside")[0]["observed"], 54.4
    )
    errors = {}
    for j, row in r["partials"]["54.4"].items():
        cols = row["columns"]
        for spin in (2, 3):
            b, u = transfer._ports(cols, spin, row["flux_error"])
            s = 1 + complex(*cols[0][spin])
            delta = exchange.timing_error(s, exchange.TICKS)
            for col in cols:
                if col[0] == 2:
                    errors[int(j), spin - 2, col[1]] = (
                        abs(sin(alpha)) * u * abs(complex(*col[spin])) * delta / b
                        if b
                        else 0
                    )
    return [phases.reading(m, errors, a) for a in (20, 30, 70, 140)]


def readings(m):
    return {
        f"{a} deg {k}": readout.intensities(m, 54.4, a)[k]
        for a, k in ((20, "two_p"), (30, "real"), (70, "lam"), (140, "real"))
    }


def bracket_and_scale():
    path = heldout.HERE / "data/target34-bracket50.json"
    r = exchange.model(path, "outside", transfer.TARGET)
    obs = list(heldout.observations())
    fixed = [heldout.forecast(p["angle_deg"]) for p in obs]
    paired = []
    for p in obs:
        angle = p["angle_deg"]
        lo, hi = [readout.intensities(r, e, angle)["excitation"] for e in (49.9, 50.1)]
        lower, upper = [2 * p[k] - p["observed"] for k in ("lower", "upper")]
        paired.append(
            dict(
                angle_deg=angle,
                line49_9=lo,
                line50_1=hi,
                half_mix=(lo + hi) / 2,
                half_mix_signed_bars=mixture.signed_error((lo + hi) / 2, p),
                all_mixtures_miss=max(lo, hi) < lower or min(lo, hi) > upper,
            )
        )
    return dict(
        two_line_diagnostic=paired,
        shared_50_eV_multiplier_if_applied_to_observations_and_bars=[
            max(
                v / (2 * p["upper"] - p["observed"])
                for v, p in zip(fixed, obs, strict=True)
            ),
            min(
                v / (2 * p["lower"] - p["observed"])
                for v, p in zip(fixed, obs, strict=True)
            ),
        ],
    )


def unobserved_cross_section(run, energy):
    """Finite unobserved reaction cross section summed over the incident partial waves."""
    k_squared = 2 * energy / readout.HARTREE_EV
    cross = fsum(
        (2 * int(j) + 1)
        * weight
        * transfer._ports(block["columns"], spin, block["flux_error"])[1] ** 2
        for j, block in run["partials"][str(float(energy))].items()
        for spin, weight in zip((2, 3), readout.SPIN_WEIGHTS, strict=True)
    )
    return pi * cross / k_squared


def supply_control(states):
    path = experiment.COLUMNS / f"target{states}.json"
    fifty = heldout.HERE / f"data/target{states}-50.json"
    alpha = exchange.training(path, "outside")[0]["observed"]
    reference = unobserved_cross_section(readout.archive(path), 100)
    spectra = {}
    models = []
    for p in (path, fifty):
        run = readout.archive(p)
        spectrum = {
            float(e): unobserved_cross_section(run, float(e)) for e in run["partials"]
        }
        angles = {e: alpha * (v / reference) for e, v in spectrum.items()}
        spectra.update(spectrum)
        models.append(
            exchange.transform(
                run, angles, "outside", exchange.directions(p, "outside")
            )
        )
    obs = list(heldout.observations())
    values = [
        readout.intensities(models[1], 50, r["angle_deg"])["excitation"] for r in obs
    ]
    return dict(
        unobserved_cross_section=spectra,
        alpha100=alpha,
        alpha50=alpha * spectra[50] / reference,
        within_50=sum(
            abs(mixture.signed_error(v, r)) <= 2
            for v, r in zip(values, obs, strict=True)
        ),
        measurements_50=[
            dict(
                angle_deg=r["angle_deg"],
                observed=r["observed"],
                lower=r["lower"],
                upper=r["upper"],
                candidate=v,
                reference=r["standard"],
                candidate_signed_bars=mixture.signed_error(v, r),
                reference_signed_bars=mixture.signed_error(r["standard"], r),
            )
            for v, r in zip(values, obs, strict=True)
        ],
        decisive=readings(models[0]),
        prior_controls=study.audit(models[0], path),
    )


def crossed_calibrations():
    obs = list(heldout.observations())
    result = []
    for n in (34, 36):
        source = experiment.COLUMNS / f"target{n}.json"
        for m in (34, 36):
            calibration = experiment.COLUMNS / f"target{m}.json"
            fifty = exchange.model(
                heldout.HERE / f"data/target{n}-50.json", "outside", calibration
            )
            prior = exchange.model(source, "outside", calibration)
            z = [
                mixture.signed_error(
                    readout.intensities(fifty, 50, p["angle_deg"])["excitation"], p
                )
                for p in obs
            ]
            result.append(
                dict(
                    collision_states=n,
                    calibration_states=m,
                    within_50=sum(abs(t) <= 2 for t in z),
                    decisive=readings(prior),
                    cross_section_107=readout.intensities(fifty, 50, 107)["excitation"],
                )
            )
    return result


def results():
    candidates = {}
    for path in (transfer.TARGET, experiment.COLUMNS / "target36.json"):
        variants = (
            (
                "total",
                "direct",
                "repeat",
                "survival",
                "pair",
                "elastic",
                "standing",
                "half",
                "inside",
                "outside",
            )
            if path == transfer.TARGET
            else ("outside",)
        )
        for kind in variants:
            m = exchange.model(path, kind)
            candidates[path.stem + "_" + kind] = dict(
                calibration=exchange.training(path, kind)[0],
                decisive=readings(m),
                **study.audit(m, path),
            )
    path = transfer.TARGET
    grid = {}
    for n in (128, 256, 512):
        grid[n] = dict(
            alpha100=exchange.training(path, "outside", n)[0]["observed"],
            readings=readings(exchange.model(path, "outside", ticks=n)),
        )
    raw = readout.archive(path)
    sensitivity = {}
    for name, value in exchange.training(path, "outside")[0].items():
        alpha = compact.orbital_angle(raw, value, 54.4)
        m = exchange.transform(
            raw, {54.4: alpha}, "outside", exchange.directions(path, "outside")
        )
        sensitivity[name] = readings(m)
    low_energy = {}
    for n in (34, 36):
        p = experiment.COLUMNS / f"target{n}.json"
        separate = heldout.HERE / f"data/target{n}-50.json"
        trial = exchange.model(separate, "outside", p)
        base = readout.archive(separate)
        obs = list(heldout.observations())
        low_energy[str(n)] = dict(
            full_partial_waves=len(base["partials"]["50.0"]),
            maximum_flux_defect=max(
                row["flux_error"] for row in base["partials"]["50.0"].values()
            ),
            above_threshold_states_near_50=[
                [l, i, (en - base["target"]["energies"][0]) * readout.HARTREE_EV]
                for l, i, en in base["target"]["spectrum"]
                if 49 < (en - base["target"]["energies"][0]) * readout.HARTREE_EV < 55
            ],
            maximum_absolute_elastic_phase_deg=max(
                abs(degrees(phase(1 + complex(*row["columns"][0][s]))))
                for run in (base, readout.archive(p))
                for blocks in run["partials"].values()
                for row in blocks.values()
                for s in (2, 3)
            ),
            measurements=[
                dict(
                    angle_deg=r["angle_deg"],
                    observed=r["observed"],
                    uncorrected=readout.intensities(base, 50, r["angle_deg"])[
                        "excitation"
                    ],
                    predicted=readout.intensities(trial, 50, r["angle_deg"])[
                        "excitation"
                    ],
                    signed_bars=mixture.signed_error(
                        readout.intensities(trial, 50, r["angle_deg"])["excitation"], r
                    ),
                )
                for r in obs
            ],
        )
    return dict(
        candidate_controls=candidates,
        timing_grid=grid,
        fixed_strength_timing_bounds=timing_bounds(),
        calibration_endpoint_readings=sensitivity,
        energy_conflict=energy_conflict(),
        reference_passing_conflict=reference_passing_conflict(),
        independent_50_eV_solutions=low_energy,
        crossed_calibrations=crossed_calibrations(),
        apparatus=bracket_and_scale(),
        total_supply_control={n: supply_control(n) for n in (34, 36)},
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    dest = parser.parse_args().output
    dest.write_text(json.dumps(results(), indent=2, allow_nan=False) + "\n")
