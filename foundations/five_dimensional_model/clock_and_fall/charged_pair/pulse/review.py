"""Reproduce the production score and analyse receiver records without a new solve."""

from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from rip_queue.field_wave import LEVELS, MODES, assess, combine
from rip_queue.parallel_reductions import verified_steps
from . import solve

REVISION = "be5afd5d92bc84cfa0443e8270f4c5a8062624c7"
SCORE = "1a91fe3307874707989281b8c574ca40"
DIGEST = "21b2feaa137bcabaffc3d5a48b811bdc65517d307d9d4b70879f6694e8aea9f3"
RESULTS = Path("build/brain-compute/results")
OUT = Path("build/field-and-observer/pulse")
R1, R2, MU = 2.0, 1.5 * np.sqrt(2), 1 / np.sqrt(2)


def peak(y):
    return float(np.max(np.abs(y)))


def transfer(t, first, speed, delay=None):
    """Predict slant fractional rate from the axial rate of an outgoing dipole."""
    # For z = r * rate / cos(theta), aligned transfer is
    # (d/dt + speed/r2) / (d/dt + speed/r1), with zero prehistory.
    weight = np.exp(speed * t / R1)
    filtered = first + speed * (1 / R2 - 1 / R1) * integral(t, first * weight) / weight
    lag = (R2 - R1) / speed if delay is None else delay
    return (MU * R1 / R2) * np.interp(t - lag, t, filtered, left=0.0)


def two_clocks(t, first, second):
    """Same denominator for both hypotheses. No source inputs or trial labels."""
    norm = peak(second)
    if not norm:
        raise ValueError("No second-clock signal")
    return {str(v): peak(transfer(t, first, v) - second) / norm for v in (1, 0.8)}


def collect():
    """Follow all 396 parent hashes, then replay each panel and the final reduction."""
    seen = set()

    def read(job, digest, name):
        data = (RESULTS / (job + ".json")).read_bytes()
        if job in seen or sha256(data).hexdigest() != digest:
            raise ValueError(f"Repeated or changed packet {job}")
        seen.add(job)
        packet = json.loads(data)
        run = packet["run"]
        if (
            run["id"] != job
            or run["revision"] != REVISION
            or run["status"] != "completed"
            or not verified_steps(run, packet["receipts"])
        ):
            raise ValueError(f"Invalid receipt {job}")
        return run, packet["files"][name + ".json"]["data"]

    run, score = read(SCORE, DIGEST, "score")
    panels, waves = [], {}
    for job, digest in score.pop("inputs").items():
        _, panel = read(job, digest, "panel")
        packets = []
        for parent, key in panel.pop("inputs").items():
            info, wave = read(parent, key, "wave")
            p = info["parameters"]
            packets.append((p, {"wave.json": wave}))
            waves[index(p)] = wave
        replay = assess(packets, panel["n"], panel["mode"], False)
        if replay != panel:
            raise ValueError(f"Panel differs {job}")
        panels.append(replay)
    if len(seen) != 397 or json.loads(json.dumps(combine(panels, False))) != score:
        raise ValueError("Final reduction differs")
    return waves, score, run["verdict"]


def index(p):
    return (
        p["n"],
        p["mode"],
        p["radius"],
        p["power"],
        p["frequency"],
        p["speed"],
        p["temporal"],
    )


def fit_lag(t, template, observed):
    """Minimum max error over a common lag range, with uniform samples from zero."""
    dt = t[1]
    end = 2 * (R2 - R1)
    if template[0] != 0 or t[0] != 0 or not np.allclose(np.diff(t), dt):
        raise ValueError("Expected initial rest and uniform receiver samples")
    # Each delay bin interpolates between two shifts by integer sample counts.
    # Within it the largest absolute residual is the upper envelope of lines.
    best = (np.inf, 0)
    left = template.copy()
    for j in range(int(np.ceil(end / dt))):
        right = np.r_[0.0, left[:-1]]
        a, b = left - observed, right - observed
        left = right
        # A same-sign residual cannot shrink below both endpoint magnitudes.
        if np.max(np.minimum(np.abs(a), np.abs(b)) * (a * b > 0)) > best[0]:
            continue
        base = np.where(b >= a, a, -a)
        slope = np.abs(b - a)
        lo, hi = 0.0, min(1.0, end / dt - j)
        for _ in range(32):
            mid = (lo + hi) / 2
            y = base + mid * slope
            if y.max() > -y.min():
                hi = mid
            else:
                lo = mid
        for frac in (0.0, hi, min(1.0, end / dt - j)):
            best = min(best, (peak(base + frac * slope), (j + frac) * dt))
    return best[1], best[0]


def integral(t, x):
    return np.r_[0.0, np.cumsum(np.diff(t) * (x[1:] + x[:-1]) / 2)]


def electric_offset(t, axial, oblique):
    """Calibrate relative timing using only the two co-located electric receivers."""
    h = R1**2 / 2 * np.asarray(axial)
    weight = np.exp(t / R1)
    u = integral(t, weight * h) / weight
    target = 2 * R2 * integral(t, np.asarray(oblique))
    template = (
        -h
        + (1 / R1 + 1 / R2) * integral(t, h)
        + (1 / R2**2 - 1 / (R1 * R2) - 1 / R1**2) * integral(t, u)
    )
    lag, _ = fit_lag(t, template, target)
    return lag - (R2 - R1)


def receiver_scores(t, traces):
    first, second = (np.array(traces[k]) for k in ("clock", "slant_clock"))
    errors = two_clocks(t, first, second)
    norm = peak(second)
    offset = electric_offset(t, traces["axial"], traces["oblique"])
    calibrated, free, lags = {}, {}, {}
    for key in errors:
        v = float(key)
        template = transfer(t, first, v, delay=0)
        lag, err = fit_lag(t, template, second)
        free[key], lags[key] = err / norm, lag
        delay = (R2 - R1) / v + offset
        if delay < 0:
            raise ValueError("Prediction needs future samples")
        calibrated[key] = peak(transfer(t, first, v, delay) - second) / norm
    return dict(
        synchronized=errors,
        free_timing=free,
        fitted_lags=lags,
        electric_timing=calibrated,
        offset=offset,
    )


def shifted_scores(t, traces, shift):
    """Translate both far receivers in whole ticks. Use only observed or quiet times."""
    ticks = round(shift / t[1])
    if not np.isclose(ticks * t[1], shift):
        raise ValueError("Timing control must use whole ticks")
    stop = len(t) + min(ticks, 0)
    shifted = {k: traces[k][:stop] for k in ("clock", "axial")}
    for k in ("slant_clock", "oblique"):
        x = np.asarray(traces[k])
        shifted[k] = np.pad(x, (ticks, 0))[:stop] if ticks >= 0 else x[-ticks:]
    return receiver_scores(t[:stop], shifted)


def clocks(waves):
    rows = []
    for key, w in sorted(waves.items()):
        n, mode, radius, power, frequency, speed, temporal = key
        t = np.arange(w["steps"] + 1) * w["dt"]
        scores = receiver_scores(t, w["traces"])
        other = "0.8" if speed == "1" else "1"
        row = dict(
            n=n,
            mode=mode,
            radius=radius,
            power=power,
            frequency=frequency,
            speed=speed,
            temporal=temporal,
            offset=scores["offset"],
        )
        for name in ("synchronized", "free_timing", "electric_timing", "fitted_lags"):
            row[name] = scores[name][speed]
            row[name + "_other"] = scores[name][other]
        if n == LEVELS[-1]:
            for label, shift in (("early", -1 / 32), ("late", 1 / 32)):
                altered = shifted_scores(t, w["traces"], shift)
                row[label + "_offset_error"] = altered["offset"] - shift
                for name in ("synchronized", "electric_timing"):
                    row[label + "_" + name] = altered[name][speed]
                    row[label + "_" + name + "_other"] = altered[name][other]
        rows.append(row)
    return rows


def reference_records(row, w, subdivision=1):
    """Refine the receiver times while keeping the same piecewise-linear motion."""
    t = np.arange(w["steps"] + 1) * w["dt"]
    times = np.arange(w["steps"] * subdivision + 1) * (w["dt"] / subdivision)
    q = np.interp(times, t, w["traces"]["q"])
    fields = solve.reference(
        times, q, float(row["radius"]), row["power"], float(row["speed"]), row["mode"]
    )
    return times, fields


def check_trace(row, w):
    """Independently recover the signed residuals and all three max errors."""
    t, predicted = reference_records(row, w)
    q = np.array(w["traces"]["q"])
    wrong = solve.reference(
        t,
        q,
        float(row["radius"]),
        row["power"],
        0.8 if row["speed"] == "1" else 1.0,
        row["mode"],
    )
    instant = solve.instant(q, row["mode"])
    for k in solve.SENSORS:
        x = np.asarray(w["traces"][k])
        residual = x - predicted[k]
        i = np.argmax(abs(residual))
        values = [
            peak(residual),
            peak(predicted[k]),
            peak(x - wrong[k]),
            peak(x - instant[k]),
        ]
        saved = [
            w[key][k]
            for key in ("errors", "peaks", "wrong_speed_error", "instant_error")
        ]
        if not (
            np.allclose(values, saved, atol=1e-14, rtol=1e-12)
            and np.allclose(residual, w["residuals"][k], atol=1e-14, rtol=1e-12)
        ):
            raise ValueError(f"Trace mismatch {index(row)} {k}")
        row[k + "_signed_peak_error"] = float(residual[i] / peak(predicted[k]))
        row[k + "_time"] = float(t[i])
    row["clock_integral"] = w["clock_integral"]
    row["clock_integral_reference"] = float(integral(t, predicted["clock"])[-1])
    if row["mode"] == "supported":
        bare = solve.reference(
            t, q, float(row["radius"]), row["power"], float(row["speed"]), "unsupported"
        )["clock"]
        row["remove_support_fixed_motion"] = peak(bare - predicted["clock"]) / peak(
            predicted["clock"]
        )
    row["max_relative"] = max(w["relative"].values())
    row["early_fraction"] = max(w["early"][k] / w["peaks"][k] for k in solve.SENSORS)
    row["speed_margin_ratio"] = min(
        w["wrong_speed_error"][k] / w["errors"][k] for k in ("clock", "slant_clock")
    )
    row["instant_margin_ratio"] = min(
        w["instant_error"][k] / w["errors"][k] for k in solve.SENSORS
    )


def timing_control(row, w, subdivision):
    t, fields = reference_records(row, w, subdivision)
    scores = receiver_scores(t, fields)
    other = "0.8" if row["speed"] == "1" else "1"
    for name in ("free_timing", "electric_timing"):
        for speed, suffix in ((row["speed"], ""), (other, "_other")):
            row[f"reference_{subdivision}_{name}" + suffix] = scores[name][speed]


def convergence(row, waves):
    """Use only the common time samples. This does not change the production score."""
    n, *key = index(row)
    coarse, fine = waves[(n // 2, *key)], waves[(n, *key)]
    for k in ("q", *solve.SENSORS):
        x = np.asarray(fine["traces"][k])[::2]
        y = np.asarray(coarse["traces"][k])
        row["change_" + k] = peak(x - y) / peak(x)
        if k != "q":
            if row["temporal"] == 1:
                shorter = waves[(n, *key[:-1], 2)]
                row["half_dt_" + k] = peak(shorter["residuals"][k][::2]) / peak(
                    fine["residuals"][k]
                )
            row["ratio_" + k] = coarse["relative"][k] / fine["relative"][k]
            # Test cancellation of a leading h^2 term in the signed discrepancies.
            e0 = np.asarray(coarse["residuals"][k])
            e1 = np.asarray(fine["residuals"][k])[::2]
            row["extrapolated_error_" + k] = peak((4 * e1 - e0) / 3) / fine["peaks"][k]
        if row["mode"] == "supported":
            for alt in ("driven", "unsupported"):
                z = waves[(n, alt, *key[1:])]["traces"][k]
                row[alt + "_change_" + k] = peak(
                    np.asarray(fine["traces"][k]) - z
                ) / peak(fine["traces"][k])


def timing_page(rows):
    preview = []
    for r in rows:
        item = {"n": r["n"], "speed": r["speed"], "max": r["max_relative"]}
        for key in r:
            if key.endswith("_other") and not key.startswith("fitted"):
                name = key.removesuffix("_other")
                item[name] = [r[name], r[key]]
        preview.append(item)
    template = Path(__file__).with_name("timing.template.html").read_text()
    (OUT / "timing.html").write_text(
        template.replace("__ROWS__", json.dumps(preview, allow_nan=False))
    )


def main():
    import csv

    waves, _, verdict = collect()
    rows = clocks(waves)
    print("Replayed reductions of", len(waves), "simulations, verdict", verdict)
    for row in rows:
        w = waves[index(row)]
        check_trace(row, w)
        if row["n"] > LEVELS[0]:
            convergence(row, waves)
        if row["n"] == LEVELS[-1]:
            for subdivision in (1, 4):
                timing_control(row, w, subdivision)
    OUT.mkdir(exist_ok=True, parents=True)
    timing_page(rows)
    with (OUT / "records.csv").open("w") as stream:
        writer = csv.DictWriter(
            stream, fieldnames=list(dict.fromkeys(k for r in rows for k in r))
        )
        writer.writeheader()
        writer.writerows(rows)
    for n in LEVELS:
        group = [r for r in rows if r["n"] == n]
        print(
            n,
            "below 1%",
            sum(r["max_relative"] < 0.01 for r in group),
            "worst",
            max(r["max_relative"] for r in group),
        )
        for name in (
            "synchronized",
            "free_timing",
            "electric_timing",
            "reference_1_free_timing",
            "reference_4_free_timing",
            "early_synchronized",
            "early_electric_timing",
            "late_synchronized",
            "late_electric_timing",
        ):
            if name in group[0]:
                print(
                    name,
                    sum(r[name] < r[name + "_other"] for r in group),
                    max(r[name] for r in group),
                    min(r[name + "_other"] for r in group),
                )
    for k in ("energy_error", "gauss", "static_charge", "mass_dipole"):
        print(
            k,
            max(
                abs(w[k] - (k == "mass_dipole" and key[1] == "unsupported"))
                for key, w in waves.items()
            ),
        )


if __name__ == "__main__":
    main()
