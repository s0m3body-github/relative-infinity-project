"""Paired replays, tag each observable with its original units and controls."""

import argparse
from fractions import Fraction as Q
from math import acos, exp, pi, sqrt
from pathlib import Path
from statistics import mean
import numpy as np

from simulator import evidence, protocols
from simulator.local import pi_interval
from gravity.quantum_exchange.triangle import registers
from .energy import write
from . import loop
from .pair import receiver, swap

HERE = Path(__file__).resolve().parent
TOL = Q(1, 1000)


def row(case, setting, obs, estimate, baseline, standard, control, uncertainty=None):
    return dict(
        case=case,
        setting=setting,
        observed=obs,
        reported_se=uncertainty,
        reduced=estimate,
        original=baseline,
        standard=standard,
        control=control,
        reduced_minus_observed=estimate - obs,
        original_minus_observed=baseline - obs,
        standard_minus_observed=standard - obs,
        reduced_minus_original=estimate - baseline,
        reduced_minus_standard=estimate - standard,
        original_minus_standard=baseline - standard,
        control_minus_observed=None if control is None else control - obs,
    )


def swap_records():
    rows = []
    allrows = evidence.rows(
        HERE.parent / "cavity_memory/results/circuit_predictions.csv"
    )
    for split in ("interleaved", "time_forward"):
        records = [r for r in allrows if r["split"] == split]
        (cfg,) = [
            r
            for r in evidence.rows(
                HERE.parent / "phase_current/results/swap_scores.csv"
            )
            if r["split"] == split and r["k"] == "0"
        ]
        initial = Q(cfg["phase_rad"]) / sum(pi_interval(46))
        rate = Q(cfg["fit_MHz"]) / 1000
        for r in records:
            t = int(r["ns"])
            count = initial + t * rate
            base = float(cfg["offset"]) + float(cfg["drift_per_us"]) * t / 1000
            amp = float(cfg["amplitude"]) * exp(-t / 1500)
            reduced = base + amp * (2 * float(swap(count)) - 1)
            original = base + amp * (2 * float(protocols.swap_population(count)) - 1)
            rows.append(
                row(
                    "swap_" + split,
                    t,
                    float(r["observed"]),
                    reduced,
                    original,
                    float(r["standard"]),
                    float(r["erased"]),
                    float(r["block_sem"]),
                )
            )
    return rows


def fringe(detuning, analyser=Q(0), erase=False):
    p = [receiver(detuning * k / 1000, analyser, erase) for k in range(4)]
    a, b, c = [y - x for x, y in zip(p, p[1:])]
    if abs(b) < Q(1, 10**8):
        return None
    value = float((a + c) / (2 * b))
    return 1000 * acos(value) / (2 * pi) if abs(value) <= 1 else None


def ramsey_records():
    rows = []
    diagnostics = []
    for r in evidence.rows(HERE.parent / "phase_current/data/ramsey_frequencies.csv"):
        d = Q(r["detuning_MHz"])
        f = fringe(d)
        rows.append(
            row(
                "ramsey_MHz",
                str(d),
                float(r["observed_MHz"]),
                f,
                evidence.simulated_fringe_mhz(d),
                float(d),
                fringe(d, erase=True),
            )
        )
        diagnostics.append(
            dict(
                detuning_MHz=float(d),
                ordinary_MHz=f,
                inverted_analyser_MHz=fringe(d, Q(1, 2)),
                erased_MHz=fringe(d, erase=True),
                initial_p=float(receiver(0)),
                inverted_initial_p=float(receiver(0, Q(1, 2))),
            )
        )
    return rows, diagnostics


def ramsey_traces():
    archived = evidence.rows(
        HERE.parent / "phase_current/results/ramsey_predictions.csv"
    )
    settings = evidence.rows(HERE.parent / "phase_current/results/ramsey_scores.csv")
    out = []
    for config in settings:
        d = Q(config["detuning_MHz"])
        data = [r for r in archived if Q(r["detuning_MHz"]) == d]
        t = np.array([float(r["delay_ns"]) for r in data])
        envelope = np.exp(-float(config["phase_decay_per_ns"]) * t)
        ang = 2 * np.pi * float(d) * t / 1000
        design = np.column_stack(
            [np.ones_like(t), envelope * np.cos(ang), envelope * np.sin(ang)]
        )
        cal = t <= 60
        observed = np.array([float(r["displaced_readout"]) for r in data])
        baseline, c, s = np.linalg.lstsq(design[cal], observed[cal], rcond=None)[0]
        for i, r in enumerate(data):
            if cal[i]:
                continue
            turns = d * Q(r["delay_ns"]) / 1000
            co = 1 - 2 * receiver(turns)
            si = 2 * receiver(turns, Q(1, 4)) - 1
            pred = baseline + envelope[i] * (c * float(co) + s * float(si))
            ref = float(design[i] @ np.array([baseline, c, s]))
            out.append(
                row(
                    "ramsey_trace",
                    f"{float(d)} MHz, {t[i]} ns",
                    observed[i],
                    pred,
                    float(r["phase"]),
                    ref,
                    float(r["erased"]),
                )
            )
    return out


def loop_records(out):
    polys = loop.polynomials()
    xmax = Q(4, 5) * pi_interval(50)[1]
    bern = loop.bernstein(polys, xmax)
    terms = {}
    for t in [100, 200]:
        x, dx = loop.argument(t)
        for s in [-1, 0, 1]:
            terms[t, s] = loop.terms_at(polys, x, s)
    bands = []
    hard = None
    measured = evidence.rows(
        HERE.parents[2] / "gravity/quantum_exchange/triangle/figure2.csv"
    )
    for L in range(len(polys)):
        weights = [int(j <= L) for j in range(len(polys))]
        bound = loop.uniform_error(bern, weights, 2 * L + 2, xmax)
        maximum = max(abs(sum(values[L + 1 :])) for values in terms.values())
        pred = [
            float(sum(terms[int(r["time_ns"]), int(r["phase"])][: L + 1]))
            for r in measured
        ]
        errors = [v - float(r["contrast"]) for r, v in zip(measured, pred, strict=True)]
        bands.append(
            dict(
                max_lag=L,
                max_difference_at_six=float(maximum),
                uniform_upper=float(bound),
                measured_rms=evidence.rms(errors),
                signs_correct=sum(
                    v * float(r["contrast"]) > 0
                    for r, v in zip(measured, pred)
                    if int(r["phase"])
                ),
                in_graphic_range=sum(
                    float(r["graphic_low"]) <= v <= float(r["graphic_high"])
                    for r, v in zip(measured, pred)
                ),
            )
        )
        if hard is None and bound < TOL:
            hard = L
    assert hard == 5
    write(out / "loop_cutoffs.csv", bands)
    write(
        out / "loop_terms.csv",
        [
            dict(ns=t, phase_quarters=s, lag=j, contrast=float(v))
            for (t, s), vs in terms.items()
            for j, v in enumerate(vs)
        ],
    )
    # Find the candidate via the sufficient condition on the six samples, then certify
    # the full continuum and exclude every smaller bandwidth using positivity.
    candidate = None
    for L in range(1, 255):
        w = loop.sine_taper(L, len(polys))
        if (
            max(abs(sum((1 - a) * v for a, v in zip(w, vs))) for vs in terms.values())
            < TOL
        ):
            candidate = L
            break
    if candidate is None:
        raise ArithmeticError("No positive bandwidth succeeded")
    uniform = loop.all_phase_bound(bern, w, xmax)
    assert uniform < TOL and loop.optimality_certificate(polys, candidate - 1, TOL)
    write(
        out / "positive_certificate.csv",
        [
            dict(
                first_certified_lag=candidate,
                excluded_through=candidate - 1,
                tolerance=float(TOL),
                uniform_error_upper=float(uniform),
                polynomial_order=loop.ORDER,
                max_time_ns=200,
            )
        ],
    )
    rows = []
    for r in measured:
        t, s = int(r["time_ns"]), int(r["phase"])
        vs = terms[t, s]
        original, original_error = registers.readout(t, s)
        x, dx = loop.argument(t)
        assert (
            abs(sum(vs) - original)
            <= loop.remainder(x, loop.ORDER) + 4 * dx + original_error
        )
        for case, reduced in (
            ("loop_full_sum", sum(vs)),
            ("loop_lag1", sum(vs[:2])),
            ("loop_lag3", sum(vs[:4])),
            ("loop_lag5", sum(vs[: hard + 1])),
            ("loop_positive", sum(v * a for v, a in zip(vs, w))),
        ):
            rows.append(
                row(
                    case,
                    f"{t} ns, {s} pi/2",
                    float(r["contrast"]),
                    float(reduced),
                    float(original),
                    evidence.standard.triangle_contrast(t, s),
                    float(vs[0]),
                )
            )
    return rows


def main(out):
    out.mkdir(exist_ok=True, parents=True)
    records = swap_records()
    ramsey, diagnostics = ramsey_records()
    write(out / "ramsey_phase_check.csv", diagnostics)
    records += ramsey + ramsey_traces() + loop_records(out)
    write(out / "predictions.csv", records)
    totals = []
    for case in dict.fromkeys(r["case"] for r in records):
        z = [r for r in records if r["case"] == case]

        def rms(k):
            return sqrt(mean(r[k] ** 2 for r in z))

        totals.append(
            dict(
                case=case,
                points=len(z),
                reduced_rms=rms("reduced_minus_observed"),
                original_rms=rms("original_minus_observed"),
                standard_rms=rms("standard_minus_observed"),
                control_rms=(
                    None if z[0]["control"] is None else rms("control_minus_observed")
                ),
                max_distance_to_original=max(
                    abs(r["reduced_minus_original"]) for r in z
                ),
                max_abs_error=max(abs(r["reduced_minus_observed"]) for r in z),
            )
        )
    write(out / "scores.csv", totals)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, default=Path("build/shared-phase"))
    main(p.parse_args().out)
