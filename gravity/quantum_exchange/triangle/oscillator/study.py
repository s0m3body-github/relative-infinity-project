"""Compare the root and flat controller laws at the archived experimental readouts."""

import argparse
import csv
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

from gravity.quantum_exchange.triangle.full_controller.dynamics import driven
from gravity.quantum_exchange.triangle.full_controller.study import (
    TIMES,
    WINDOWS,
    data,
    ripple,
    ripple_bounds,
    save,
)
from simulator.evidence import photon_number_timing
from .evolution import simulate

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
# Draw the same triangle first at the historical center, then at width squared.
# The original archive's 128-wide fixed packet was used only for the six contrasts.
CONFIGS = [
    (n, w, k, law)
    for n, w in ((24, 24), (576, 24))
    for k in ("fixed", "locked")
    for law in ("flat", "root")
]
CONFIGS += [
    (24, 24, k, law) for k in ("fixed", "locked") for law in ("flat-box", "root-box")
]
CONFIGS += [(576, 24, "coherent", "root"), (128, 128, "fixed", "root")]


def name(config):
    n, w, kind, law = config
    return f"{kind}-N{n}-w{w}-{law}" if kind != "coherent" else f"coherent-N{n}-{law}"


def compute(config):
    n, w, kind, law = config
    full = n != 128
    times = np.unique(np.r_[TIMES, 100, 200]) if full else np.array([0.0, 100.0, 200.0])
    rows = []
    trace = None
    for sign in (1, 0, -1):
        grid = times if sign == 1 else np.array([0.0, 100.0, 200.0])
        p = simulate(
            n,
            w,
            sign * np.pi / 2,
            kind,
            law.startswith("root"),
            grid,
            law.endswith("box"),
        )
        for t in (100, 200):
            pop = p[np.searchsorted(grid, t)]
            rows.append((sign, t, pop[2] - pop[1]))
        if full and sign == 1:
            trace = p[np.searchsorted(grid, TIMES)]
    print("Computed", name(config), flush=True)
    return config, rows, trace


def classical_refs():
    refs = {}
    for sign in (1, 0, -1):
        times = (
            np.unique(np.r_[TIMES, 100, 200])
            if sign == 1
            else np.array([0.0, 100.0, 200.0])
        )
        phases = [
            driven(times, sign * np.pi / 2, common=i * np.pi / 16) for i in range(16)
        ]
        for kind, p in (("fixed", np.mean(phases, axis=0)), ("locked", phases[0])):
            for t in (100, 200):
                pop = p[np.searchsorted(times, t)]
                refs[kind, sign, t] = pop[2] - pop[1]
            if sign == 1:
                refs[kind, "trace"] = p[np.searchsorted(times, TIMES)]
    return refs


def report(results, out):
    refs = classical_refs()
    obs, lo, hi = data()
    traces = {}
    with (ROOT / "figure2.csv").open() as f:
        contrasts = {
            (int(r["phase"]), int(r["time_ns"])): float(r["contrast"])
            for r in csv.DictReader(f)
        }
    points = []
    for conf, rows, p in results:
        key = name(conf)
        ref = "fixed" if conf[2] == "fixed" else "locked"
        for sign, t, v in rows:
            y = contrasts[sign, t]
            s = refs[ref, sign, t]
            points.append((key, sign, t, y, v, s, v - y, s - y, v - s))
        if p is not None:
            traces[key] = (p, refs[ref, "trace"])
    save(
        out / "contrasts.csv",
        (
            "model",
            "phase_quarters",
            "ns",
            "observed",
            "finite",
            "classical",
            "finite_minus_observed",
            "classical_minus_observed",
            "finite_minus_classical",
        ),
        points,
    )
    scores = []
    residuals = []
    bounds = []
    for key, (p, std) in traces.items():
        for obsname, fn in (("population", lambda a: a), ("ripple", ripple)):
            y, f, s = fn(obs), fn(p), fn(std)
            for window, mask in WINDOWS.items():
                valid = np.isfinite(y[mask])
                rms = lambda d: np.sqrt(np.mean(d[mask][valid] ** 2))
                scores.append(
                    (
                        key,
                        obsname,
                        window,
                        np.isfinite(y[mask]).sum(),
                        rms(f - y),
                        rms(s - y),
                        rms(f - s),
                    )
                )
            for k, site in zip(*np.where(np.isfinite(y))):
                o, v, z = y[k, site], f[k, site], s[k, site]
                residuals.append(
                    (key, obsname, k, TIMES[k], site + 1, o, v, z, v - o, z - o, v - z)
                )
            if key.endswith("-root") and not key.startswith("coherent"):
                g = fn(traces[key.removesuffix("root") + "flat"][0])
                yl, yh = ripple_bounds(lo, hi) if obsname == "ripple" else (lo, hi)
                a, b = ((f - g) * (f + g - 2 * bound) for bound in (yl, yh))
                for window, mask in WINDOWS.items():
                    valid = np.isfinite(y[mask])
                    bounds.append(
                        (
                            key,
                            obsname,
                            window,
                            np.sqrt(np.mean((f - g)[mask][valid] ** 2)),
                            np.max(abs((f - g)[mask][valid])),
                            np.nanmean(np.minimum(a, b)[mask]),
                            np.nanmean(np.maximum(a, b)[mask]),
                        )
                    )
    save(
        out / "waveforms.csv",
        (
            "model",
            "observable",
            "window",
            "marks",
            "finite_rms",
            "classical_rms",
            "finite_vs_classical_rms",
        ),
        scores,
    )
    save(
        out / "waveform_residuals.csv",
        (
            "model",
            "observable",
            "column",
            "ns",
            "site",
            "observed",
            "finite",
            "classical",
            "finite_minus_observed",
            "classical_minus_observed",
            "finite_minus_classical",
        ),
        residuals,
    )
    save(
        out / "root_vs_flat.csv",
        (
            "model",
            "observable",
            "window",
            "rms_difference",
            "max_mark_difference",
            "graphic_mse_difference_low",
            "graphic_mse_difference_high",
        ),
        bounds,
    )


def loop_spans(out):
    _, low, high = data()
    groups = {}
    with (out / "waveform_residuals.csv").open() as f:
        for r in csv.DictReader(f):
            if r["observable"] != "population":
                continue
            k, site = int(r["column"]), int(r["site"]) - 1
            groups.setdefault((r["model"], site), []).append(
                (
                    TIMES[k],
                    float(r["observed"]),
                    float(r["finite"]),
                    float(r["classical"]),
                    low[k, site],
                    high[k, site],
                )
            )
    rows = []
    for (model, site), samples in groups.items():
        times, obs, p, s, lo, hi = np.array(samples).T
        for label, start, stop in (("early", 20, 480), ("late", 980, 1440)):
            mask = (times >= start) & (times <= stop)

            def q(values, quantile):
                return np.quantile(values[mask], quantile)

            def span(values):
                return q(values, 0.9) - q(values, 0.1)

            rows.append(
                (
                    model,
                    site + 1,
                    label,
                    mask.sum(),
                    span(obs),
                    q(lo, 0.9) - q(hi, 0.1),
                    q(hi, 0.9) - q(lo, 0.1),
                    span(p),
                    span(s),
                )
            )
    save(
        out / "loop_spans.csv",
        (
            "model",
            "site",
            "window",
            "marks",
            "observed_span",
            "graphic_low",
            "graphic_high",
            "model_span",
            "classical_span",
        ),
        rows,
    )


def cavity(out):
    record = photon_number_timing()
    rows = record["comparison"]["points"]
    save(out / "cavity.csv", tuple(rows[0]), [tuple(row.values()) for row in rows])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=Path("build/triangle-oscillator"))
    parser.add_argument("--jobs", type=int, default=1)
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    with ProcessPoolExecutor(args.jobs) as pool:
        results = list(pool.map(compute, CONFIGS))
    report(results, args.out)
    cavity(args.out)
    loop_spans(args.out)


if __name__ == "__main__":
    main()
