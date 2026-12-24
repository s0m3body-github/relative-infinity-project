"""Held-out receiver and echo-phase predictions on eight independent acquisition files."""

import argparse
import cmath
import csv
import gzip
from collections import defaultdict
from functools import lru_cache
from math import cos, sin, remainder, tau, sqrt
from pathlib import Path
from statistics import mean

from ..phase_scan.scans import write

HERE = Path(__file__).parent
CHANNELS = ("i", "q")


def component(z, ch):
    return z.real if ch == "i" else z.imag


def other(ch):
    return "q" if ch == "i" else "i"


def average(values):
    return sum(values) / len(values)


def opposed(s):
    return (s[0] - s[2]) / 2, (s[1] - s[3]) / 2


def axes(s):
    base = (s[0] + s[2]) / 2
    return s[0] - base, s[1] - base


def transfer(ref, source, ch, scalar=False):
    """Same two orthogonal columns as receiver_cycle.calibration.both, on one ADC."""
    u, v = axes(ref)
    a, b = component(u, ch), component(v, ch)
    h, k = axes(source)
    scale = a * a + b * b
    if not scale:
        raise ValueError("Reference response vanishes on the selected channel")
    x = (a * h + b * k) / scale
    y = 0 if scalar else (b * h - a * k) / scale
    c, d = component(u, other(ch)), component(v, other(ch))
    return c * x + d * y, d * x - c * y


def axis_ratio(h, k):
    # For columns h,k of a real 2x2 matrix the product of singular values is |det|.
    tr = abs(h) ** 2 + abs(k) ** 2
    if tr == 0:
        return None
    determinant = abs((h.conjugate() * k).imag)
    top = (tr + sqrt(max(0, (tr - 2 * determinant) * (tr + 2 * determinant)))) / 2
    return min(1.0, determinant / top)


def hahn_phase(first, second, receiver):
    """Detected echo phasor for unit carrier phasors and the rephased pathway."""
    return second**2 * (first * receiver).conjugate()


def fourth(train, kind):
    if kind == "pair":
        return train[2]
    step = 1j if kind == "quarter" else -1j
    # Complex least squares for an unknown centre and a rigid rotating echo.
    phases = [1, step, -1]
    m = average(phases)
    base = average(train)
    scale = sum(
        (p - m).conjugate() * (z - base) for z, p in zip(train, phases, strict=True)
    ) / sum(abs(p - m) ** 2 for p in phases)
    return base + (-step - m) * scale


def echo(s):
    return (s[0] + s[1] - s[2] - s[3]) / 4


def reference_offset(signals, refs):
    oriented = [
        s * (r.conjugate() / abs(r)) for s, r in zip(signals, refs, strict=True) if r
    ]
    tensor = sum(z * z for z in oriented)
    if not tensor:
        raise ValueError("Calibration does not determine an axis")
    return cmath.exp(0.5j * cmath.phase(tensor))


def project(value, axis, ch):
    denom = component(axis, ch)
    if denom == 0:
        raise ValueError("Unobservable from this channel")
    return value * component(axis, other(ch)) / denom


def harmonics(n, omega):
    if remainder(omega, tau) in (0.0, tau / 2, -tau / 2):
        raise ValueError("A static or Nyquist carrier cannot resolve both quadratures")
    t = [omega * (i - (n - 1) / 2) for i in range(n)]
    return [cos(a) for a in t], [sin(a) for a in t]


def waveform(source, omega, ch):
    cosine, sine = harmonics(len(source), omega)
    a = sum(v * s for v, s in zip(cosine, source, strict=True)) / sum(
        v * v for v in cosine
    )
    b = sum(v * s for v, s in zip(sine, source, strict=True)) / sum(v * v for v in sine)
    sign = 1 if ch == "i" else -1
    return [sign * (a * s - b * c) for c, s in zip(cosine, sine, strict=True)]


def time_forecast(source, omega, ch):
    """Missing mean for a uniformly turning echo, using only the odd input samples."""
    cosine, sine = harmonics(len(source), omega)
    power = sum(v * v for v in sine)
    cmean = mean(cosine)
    scale = (-1 if ch == "i" else 1) * cmean / power
    return scale * sum(v * s for v, s in zip(sine, source, strict=True)), abs(
        scale
    ) * sqrt(len(source) * power)


@lru_cache(maxsize=1)
def readings():
    runs = defaultdict(dict)
    with gzip.open(HERE / "window_means.csv.gz", "rt", newline="") as stream:
        for r in csv.DictReader(stream):

            def z(k):
                return complex(float(r[k + "_i"]), float(r[k + "_q"]))

            runs[r["run"]][int(r["group"]), int(r["window"])] = (
                tuple(z(k) for k in ("p0", "p1", "p2", "p3")),
                z("ref") if r["ref_i"] else None,
            )
    return runs


def fid(run, rec, windows):
    ref = [average([rec[g, 0][0][p] for g in range(8)]) for p in range(3)]
    for g in range(8, 32):
        for w in windows:
            s = rec[g, w][0]
            target = opposed(s)
            for ch in CHANNELS:
                src = [component(z, ch) for z in s[:3]]
                h, k = axes(src)
                ideal = (-k, h) if ch == "i" else (k, -h)
                full = transfer(ref, src, ch)
                scalar = transfer(ref, src, ch, scalar=True)
                for i in range(2):
                    yield dict(
                        run=run,
                        group=g,
                        window=w,
                        source=ch,
                        contrast=("h", "k")[i],
                        observed=component(target[i], other(ch)),
                        prediction=full[i],
                        standard=ideal[i],
                        scalar=scalar[i],
                    )


def cycle_rows(run, rec, windows):
    groups = range(8, 32) if "-fid-" in run else [g for g in range(128) if g % 4]
    for g in groups:
        for w in windows:
            s = rec[g, w][0]
            h, k = opposed(s)
            forecasts = {
                key: fourth(s[:3], key) for key in ("pair", "quarter", "reverse")
            }
            for ch in CHANNELS:
                yield dict(
                    run=run,
                    group=g,
                    window=w,
                    channel=ch,
                    observed=component(s[3], ch),
                    **{key: component(z, ch) for key, z in forecasts.items()},
                    rank_ratio=axis_ratio(h, k)
                )


def referenced(run, rec, windows):
    training = range(0, 128, 4)
    refs = [rec[g, 0][1] for g in training]
    for w in windows:
        # Keep the fourth echo step out of calibration. Use just the two
        # positive acquisitions and the first negative acquisition.
        training_e = [
            (s[0] + s[1] - 2 * s[2]) / 4 for s in [rec[g, w][0] for g in training]
        ]
        fixed = reference_offset(training_e, [1] * len(training_e))
        offset = reference_offset(training_e, refs)
        for g in range(128):
            if g % 4 == 0:
                continue
            val = echo(rec[g, w][0])
            axis = offset * rec[g, 0][1]
            if not axis:
                raise ValueError("Unresolved interleaved reference")
            for ch in CHANNELS:
                # The reference alone selects a well-conditioned input. Give
                # the fixed-axis comparator exactly the same known coordinate.
                conditioned = abs(component(axis, ch)) >= abs(
                    component(axis, other(ch))
                )
                source = component(val, ch)
                yield dict(
                    run=run,
                    group=g,
                    window=w,
                    source=ch,
                    conditioned=conditioned,
                    observed=component(val, other(ch)),
                    prediction=project(source, axis, ch),
                    fixed=project(source, fixed, ch),
                    reference_abs=abs(axis),
                )


def rms(vals):
    return sqrt(mean(x * x for x in vals))


def error(rows, key):
    return rms([r[key] - r["observed"] for r in rows])


def diagnostics(rows, keys):
    out = dict(n=len(rows), observed_rms=rms([r["observed"] for r in rows]))
    for key in keys:
        err = [r[key] - r["observed"] for r in rows]
        out[key + "_rms"] = rms(err)
        out[key + "_bias"] = mean(err)
    return out


def summarize(run, rec, f, c, r):
    from statistics import median

    summaries = []
    for name, predicate in [
        ("first", lambda w: w == 0),
        ("first_16", lambda w: w >= 0),
        ("tail", lambda w: w < 0),
    ]:

        def select(rows):
            return [v for v in rows if predicate(v["window"])]

        cyc = select(c)
        summaries.append(
            dict(
                run=run,
                analysis="fourth",
                windows=name,
                source="iq",
                median_ratio=median(x["rank_ratio"] for x in cyc),
                **diagnostics(cyc, ("pair", "quarter", "reverse"))
            )
        )
        for ch in CHANNELS:
            if f:
                rows = [x for x in select(f) if x["source"] == ch]
                summaries.append(
                    dict(
                        run=run,
                        analysis="receiver",
                        windows=name,
                        source=ch,
                        **diagnostics(rows, ("prediction", "standard", "scalar"))
                    )
                )
            if r:
                rows = [x for x in select(r) if x["source"] == ch and x["conditioned"]]
                if rows:
                    summaries.append(
                        dict(
                            run=run,
                            analysis="reference",
                            windows=name,
                            source=ch,
                            **diagnostics(rows, ("prediction", "fixed"))
                        )
                    )
        if r:
            rows = [x for x in select(r) if x["conditioned"]]
            summaries.append(
                dict(
                    run=run,
                    analysis="reference",
                    windows=name,
                    source="selected",
                    **diagnostics(rows, ("prediction", "fixed"))
                )
            )
    return summaries


def run_study(out):
    out.mkdir(exist_ok=True, parents=True)
    total = defaultdict(list)
    summaries = []
    for run, rec in readings().items():
        windows = (*range(16), -4, -3, -2, -1)
        f = list(fid(run, rec, windows)) if "-fid-" in run else []
        r = list(referenced(run, rec, windows)) if "-echo-" in run else []
        c = list(cycle_rows(run, rec, windows))
        summaries.extend(summarize(run, rec, f, c, r))
        for label, rows in [("receiver", f), ("reference", r), ("fourth", c)]:
            for row in rows:
                for key in (
                    "prediction",
                    "standard",
                    "scalar",
                    "pair",
                    "quarter",
                    "reverse",
                    "fixed",
                ):
                    if key in row:
                        row[key + "_minus_observed"] = row[key] - row["observed"]
            total[label].extend(rows)
    for name, rows in total.items():
        write(out / (name + ".csv"), rows)
    keys = dict.fromkeys(k for row in summaries for k in row)
    write(out / "summary.csv", [{k: row.get(k, "") for k in keys} for row in summaries])


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, required=True)
    run_study(p.parse_args().out)
