"""Forecast single-photon swaps and moving-atom populations with a fixed memory boundary."""

import argparse
import csv
from fractions import Fraction as Q
from math import exp, factorial, sqrt
from pathlib import Path

import numpy as np
from scipy.optimize import least_squares, minimize_scalar

from quantum.energy_exchange.coherent.analyse import weights
from simulator.local import pi_interval
from .model import doublet, reference

HERE = Path(__file__).resolve().parent
CIRCUIT = HERE.parent / "phase_current/results"
COUNTS = HERE.parent / "detuning/data/swap_counts.csv"
CUTOFF = 30
PUBLISHED = {"B": 0.40, "C": 0.85, "D": 1.77}


def read(path):
    with path.open() as f:
        return list(csv.DictReader(f))


def save(out, name, rows):
    with (out / name).open("w") as f:
        w = csv.DictWriter(f, fieldnames=rows[0], lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def rms(x):
    return float(np.sqrt(np.mean(np.square(x))))


def residuals(observed, retained, erased, standard, standard_erased):
    return dict(
        observed=observed,
        retained=retained,
        erased=erased,
        standard=standard,
        standard_erased=standard_erased,
        retained_minus_observed=retained - observed,
        erased_minus_observed=erased - observed,
        standard_minus_observed=standard - observed,
        standard_erased_minus_observed=standard_erased - observed,
        retained_minus_standard=retained - standard,
        erased_minus_standard_erased=erased - standard_erased,
        erased_minus_retained=erased - retained,
    )


def scores(rows):
    return dict(
        points=len(rows),
        **{
            key + "_rms": rms([r[key + "_minus_observed"] for r in rows])
            for key in ("retained", "erased", "standard", "standard_erased")
        },
        **{
            key + "_max": max(abs(r[key + "_minus_observed"]) for r in rows)
            for key in ("retained", "erased")
        },
    )


def retained_fraction(rows, rms_limit, max_limit):
    """Intersect the original strict score inequalities with physical retention [0,1]."""
    diff = np.array([r["retained"] - r["erased"] for r in rows])
    err = np.array([r["erased_minus_observed"] for r in rows])
    aa, bb, cc = np.mean(diff**2), np.mean(diff * err), np.mean(err**2) - rms_limit**2
    root = sqrt(bb**2 - aa * cc)
    lo, hi = (-bb - root) / aa, (-bb + root) / aa
    for x, d in zip(err, diff, strict=True):
        if d:
            first, last = sorted(((-max_limit - x) / d, (max_limit - x) / d))
            lo, hi = max(lo, first), min(hi, last)
        elif abs(x) >= max_limit:
            raise ArithmeticError("No admissible retention")
    assert lo < 1 <= hi and 0 < lo
    boundary = rms(err + lo * diff)
    assert (
        abs(boundary - rms_limit) < 1e-12
        or abs(max(abs(err + lo * diff)) - max_limit) < 1e-12
    )
    return lo


def circuit(out):
    records, summary, block_scores = [], [], []
    shots = {
        int(r["duration_ns"]): [int(r[f"block{i}_of_200"]) for i in range(6, 11)]
        for r in read(COUNTS)
        if abs(Q(r["setting"]) - Q("0.47")) < Q("0.000001")
    }
    for split in ("interleaved", "time_forward"):
        records_split = []
        (calib,) = [
            r
            for r in read(CIRCUIT / "swap_scores.csv")
            if r["k"] == "0" and r["split"] == split
        ]
        (comp,) = [
            r
            for r in read(CIRCUIT / "swap_scores.csv")
            if r["k"] == "1" and r["split"] == split
        ]
        f = Q(calib["fit_MHz"]) / 1000
        phase = Q(calib["phase_rad"]) / sum(pi_interval(46))
        held = sorted(
            t
            for t in shots
            if ((t - 12) % 16 == 0 if split == "interleaved" else t > 200)
        )
        assert len(held) == 25
        for t in held:
            first = phase + min(t, 200) * f
            later = max(0, t - 200) * f
            z = doublet(first, later, 1, bits=32)
            zz = reference(float(first), float(later), 1)
            b = float(calib["offset"]) + float(calib["drift_per_us"]) * t / 1000
            a = float(calib["amplitude"]) * exp(-t / 1500)
            obs = sum(shots[t]) / 1000
            records_split.append(
                dict(
                    split=split,
                    ns=t,
                    block_sem=np.std(shots[t], ddof=1) / (200 * sqrt(5)),
                    **residuals(obs, *(b + a * v for v in z + zz)),
                )
            )
        for window, group in (
            ("all", records_split),
            ("after_cut", [r for r in records_split if r["ns"] > 200]),
        ):
            s = scores(group)
            summary.append(
                dict(
                    split=split,
                    window=window,
                    **s,
                    original_double_cost_rms=float(comp["test_rms"]),
                    original_monotone_max_floor=0.301 if split == "interleaved" else "",
                )
            )
        for i in range(5):
            b = [r for r in records_split if r["ns"] > 200]
            block_scores.append(
                dict(
                    split=split,
                    block=i + 6,
                    points=len(b),
                    **{
                        k + "_rms": rms([r[k] - shots[r["ns"]][i] / 200 for r in b])
                        for k in ("retained", "erased")
                    },
                )
            )
        assert (
            abs(scores(records_split)["retained_rms"] - float(calib["test_rms"])) < 1e-8
        )
        if split == "interleaved":
            floor = retained_fraction(records_split, float(comp["test_rms"]), 0.301)
            save(
                out,
                "circuit_retention.csv",
                [
                    dict(
                        lower_exclusive=floor,
                        upper_inclusive=1,
                        rms_limit=float(comp["test_rms"]),
                        max_limit=0.301,
                        cut_ns=200,
                    )
                ],
            )
        records.extend(records_split)
    save(out, "circuit_predictions.csv", records)
    save(out, "circuit_scores.csv", summary)
    save(out, "circuit_blocks.csv", block_scores)


def imbalance(t, f, finite):
    z = np.empty((len(t), CUTOFF + 1, 2))
    for i, tt in enumerate(t):
        time = Q(str(tt))
        first = min(time, Q(40)) * Q(str(f)) / 1000
        later = max(Q(0), time - 40) * Q(str(f)) / 1000
        for n in range(CUTOFF + 1):
            z[i, n] = (
                doublet(first, later, n + 1)
                if finite
                else reference(float(first), float(later), n + 1)
            )
    return z


def fit_detector(t, data, z):
    # Low and high readout levels parameterize the offset and the available contrast.
    thermal = (1 / 1.05) * (0.05 / 1.05) ** np.arange(CUTOFF + 1)
    signal = z @ thermal

    def err(q):
        b, a, r = detector_values(q)
        return b - a * np.exp(-r * t) * signal - data

    opt = least_squares(
        err,
        [0.03, 0.97, 0.015],
        bounds=([0, 0, 0], [1, 1, np.inf]),
        ftol=1e-13,
        xtol=1e-13,
        gtol=1e-13,
    )
    if not opt.success:
        raise ArithmeticError(opt.message)
    return detector_values(opt.x)


def detector_values(q):
    low, frac, rate = q
    amp = (1 - low) * frac / 2
    return low + amp, amp, rate


def vacuum_time_frequency(points):
    vacuum = [r for r in points if r["panel"] == "A"]
    t = np.array([float(r["effective_us"]) for r in vacuum])
    y = np.array([float(r["transfer"]) for r in vacuum])
    thermal = (1 / 1.05) * (0.05 / 1.05) ** np.arange(CUTOFF + 1)
    argument = 2 * np.pi * t[:, None] * np.sqrt(np.arange(1, CUTOFF + 2)) / 1000

    def loss(f):
        sectors = np.cos(argument * f)
        center, amplitude, decay = fit_detector(t, y, sectors)
        return rms(center - amplitude * np.exp(-t * decay) * (sectors @ thermal) - y)

    grid = np.linspace(40, 55, 31)
    values = np.array([loss(f) for f in grid])
    options = [grid[0], grid[-1]]
    for i in (
        np.flatnonzero((values[1:-1] < values[:-2]) & (values[1:-1] < values[2:])) + 1
    ):
        options.append(
            minimize_scalar(loss, bounds=grid[[i - 1, i + 1]], method="bounded").x
        )
    return float(min(options, key=loss))


def fit_mu(z, y, b, amplitude):
    def loss(mu):
        return np.mean((b - amplitude * (z @ weights(mu, CUTOFF)) - y) ** 2)

    grid = np.linspace(0, 4, 81)
    vals = np.array([loss(x) for x in grid])
    candidates = [0.0, 4.0]
    for i in np.flatnonzero((vals[1:-1] <= vals[:-2]) & (vals[1:-1] <= vals[2:])) + 1:
        candidates.append(
            minimize_scalar(
                loss,
                method="bounded",
                bounds=(grid[i - 1], grid[i + 1]),
                options={"xatol": 1e-12},
            ).x
        )
    return min(candidates, key=loss)


def atomic(out, markers, published):
    points = [r for r in read(markers) if r["use"] == "1"]
    vacuum = float(
        read(HERE.parent / "coherent/data/atomic_spectrum.csv")[0]["peak_kHz"]
    )
    predictions, summaries, calibrations = [], [], []
    for f, quality in (
        (vacuum, "primary"),
        (vacuum, "strict_markers"),
        (50.0, "geometry"),
        (vacuum_time_frequency(points), "vacuum_time"),
    ):
        grouped = {}
        for panel in "ABCD":
            group = [
                r
                for r in points
                if r["panel"] == panel
                and (
                    quality != "strict_markers"
                    or (
                        float(r["match_score"]) >= 0.97
                        and float(r["match_score"]) - float(r["alternative_score"])
                        >= 0.12
                    )
                )
            ]
            t = np.array([float(r["effective_us"]) for r in group])
            y = np.array([float(r["transfer"]) for r in group])
            grouped[panel] = (t, y, imbalance(t, f, False))
        t, y, z = grouped["A"]
        b, a, decay = fit_detector(t, y, z[:, :, 0])
        for panel, (t, y, z) in grouped.items():
            amp = a * np.exp(-t * decay)
            mask = t <= 15
            mu = 0.05 if panel == "A" else fit_mu(z[mask, :, 0], y[mask], b, amp[mask])
            calibrations.append(
                dict(
                    variant=quality,
                    panel=panel,
                    f_kHz=f,
                    mean=mu,
                    offset=b,
                    amplitude=a,
                    decay_per_us=decay,
                    calibration_points=len(t) if panel == "A" else sum(mask),
                )
            )
            modes = imbalance(t, f, True)
            for mode, mean in [("early", mu)] + (
                [("published", PUBLISHED[panel])]
                if published and panel != "A" and quality == "primary"
                else []
            ):
                p = (
                    (1 / 1.05) * (0.05 / 1.05) ** np.arange(CUTOFF + 1)
                    if panel == "A"
                    else weights(mean, CUTOFF)
                )
                pred = b - amp[:, None] * np.einsum("tnk,n->tk", modes, p)
                theory = b - amp[:, None] * np.einsum("tnk,n->tk", z, p)
                local = []
                for tt, obs, (keep, erase), (std, std_erase) in zip(
                    t, y, pred, theory, strict=True
                ):
                    win = "early" if tt <= 15 else "middle" if tt <= 40 else "late"
                    record = dict(
                        variant=quality,
                        preparation=mode,
                        panel=panel,
                        effective_us=tt,
                        window=win,
                        offset_control=b,
                        **residuals(obs, keep, erase, std, std_erase),
                    )
                    local.append(record)
                for win in ("early", "middle", "late"):
                    g = [r for r in local if r["window"] == win]
                    summaries.append(
                        dict(
                            variant=quality,
                            preparation=mode,
                            panel=panel,
                            window=win,
                            **scores(g),
                            offset_rms=rms([b - r["observed"] for r in g]),
                        )
                    )
                predictions.extend(local)
    save(out, "atomic_calibrations.csv", calibrations)
    save(out, "atomic_predictions.csv", predictions)
    save(out, "atomic_scores.csv", summaries)


def main(out, markers, published):
    out.mkdir(parents=True, exist_ok=True)
    # Poisson tail for mean <= 4, independent of the common phase and duration.
    tail = Q(4**31, factorial(31)) / (1 - Q(4, 32))
    assert tail < Q(1, 10**15)
    circuit(out)
    atomic(out, markers, published)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=Path("build/cavity-memory"))
    parser.add_argument("--markers", type=Path, default=HERE / "atomic_markers.csv")
    parser.add_argument("--skip-published", action="store_true")
    a = parser.parse_args()
    main(a.out, a.markers, not a.skip_published)
