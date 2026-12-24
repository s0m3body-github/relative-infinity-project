"""Simulated paired readouts. Only the scorer sees the source and true speed."""

from itertools import product
from collections import defaultdict
import sys
import numpy as np
from rip_queue.progress import report
from rip_queue.science import evidence, verdict
from . import solve, review

SPEEDS = (0.8, 0.9, 1.0)
GRID = dict(
    drive=["chirp", "double", "smooth"],
    shape=["narrow", "broad"],
    mode=["supported", "unsupported"],
    speed=["0.8", "0.9", "1"],
    samples=[256, 1024],
    block=[0, 1, 2, 3],
)
REPEATS = 128
NOISE = (0.0, 0.001, 0.005, 0.01, 0.025)
# Far site fractional drift, extra clock delay, differential gain.
SETTINGS = {"common": (0.0, 0.0, 0.0), "gain": (0.0, 0.0, 0.02)}
for sign, name in ((1, "late"), (-1, "early")):
    SETTINGS[name + "-drift"] = (sign * 0.003, 0.0, 0.0)
    for denominator in (256, 128, 64, 32):
        SETTINGS[f"{name}-{denominator}"] = (0.0, sign / denominator, 0.0)
    SETTINGS[name + "-joint"] = (sign * 0.001, sign / 256, sign * 0.01)


def source(drive, shape, mode, speed):
    t = np.linspace(0, 4, 4097)
    a, p = {"narrow": (0.625, 4), "broad": (0.875, 5)}[shape]
    x = np.maximum(0.0, t - 0.42)
    q = {
        "chirp": np.exp(-0.45 * t) * np.sin(2 * t + 2.5 * t * t),
        "double": np.exp(-t) * np.sin(6 * t) - 0.75 * np.exp(-x) * np.sin(6 * x),
        "smooth": t * t * np.exp(-2 * t) * np.sin(4 * t),
    }[drive]
    return t, solve.reference(t, q, a, p, float(speed), mode)


def receive(t, fields, samples, shift, drift, latency, gain, noise, z):
    # Reference timestamps. Keep only the shared interval, including negative-time rest.
    u = np.linspace(0, 3.75, 15 * samples // 16 + 1)
    records = []
    for i, k in enumerate(("axial", "oblique", "clock", "slant_clock")):
        far = i % 2
        time = (u - shift - latency * (i == 3)) / (1 + drift) if far else u
        if time[-1] > t[-1]:
            raise ValueError("outside waveform")
        x = np.interp(time, t, fields[k], left=0.0) * (1 + far * gain)
        if noise:
            x += noise * review.peak(x) * z[i]
        x[0] = 0.0  # known pre-trigger rest
        records.append(x)
    return (u, *records)


def infer(t, axial, oblique, clock, slant):
    lag = review.electric_offset(t, axial, oblique)

    def residuals(offset):
        return [
            review.peak(
                review.transfer(t, clock, v, (review.R2 - review.R1) / v + offset)
                - slant
            )
            / review.peak(slant)
            for v in SPEEDS
        ]

    return float(lag), residuals(0.0), residuals(lag)


def trials(drive, shape, mode, speed, samples, block, repeats=REPEATS):
    params = dict(zip(GRID, (drive, shape, mode, speed, samples, block)))
    t, fields = source(drive, shape, mode, speed)
    seed = [15122026] + [axis.index(params[k]) for k, axis in GRID.items()]
    rng = np.random.default_rng(seed)
    conditions = {f"{k}/{sigma}": [] for k in SETTINGS for sigma in NOISE}
    for j in range(repeats):
        shift = rng.uniform(-1 / 32, 1 / 32)
        z = rng.standard_normal((4, 15 * samples // 16 + 1))
        for label, (drift, latency, gain) in SETTINGS.items():
            for sigma in NOISE:
                obs = receive(t, fields, samples, shift, drift, latency, gain, sigma, z)
                lag, raw, cal = infer(*obs)
                conditions[f"{label}/{sigma}"].append([shift, lag, *raw, *cal])
        if (j + 1) % 4 == 0:
            report(j + 1, repeats, "paired noise draws")
    return dict(params=params, seed=seed, conditions=conditions)


def reduce_trials(packets):
    expected = set(product(*GRID.values()))
    groups = defaultdict(list)
    clean = True
    for p, files in packets:
        x = files["instruments.json"]
        key = tuple(p[k] for k in GRID)
        if (
            key not in expected
            or x["params"] != p
            or set(x["conditions"]) != {f"{k}/{s}" for k in SETTINGS for s in NOISE}
        ):
            raise ValueError("Unexpected or repeated observation panel")
        expected.remove(key)
        true = GRID["speed"].index(p["speed"])
        for label, rows in x["conditions"].items():
            a = np.asarray(rows)
            if a.shape != (REPEATS, 8) or not np.isfinite(a).all():
                raise ValueError("Incomplete trial records")
            if label == "common/0.0" and p["samples"] == 1024:
                clean &= bool(
                    np.all(
                        a[:, 5 + true]
                        < np.min(np.delete(a[:, 5:], true, axis=1), axis=1)
                    )
                )
            groups[(p["samples"], p["speed"], label)].append(a)
    if expected:
        raise ValueError("Missing observation panels")
    rows = []
    for (n, v, label), pieces in sorted(groups.items()):
        a = np.concatenate(pieces)
        true = GRID["speed"].index(v)

        def score(errors):
            margin = np.min(np.delete(errors, true, axis=1), axis=1) - errors[:, true]
            return dict(
                correct=int(np.sum(margin > 0)),
                ties=int(np.sum(margin == 0)),
                choices=np.bincount(np.argmin(errors, axis=1), minlength=3).tolist(),
                margin=np.percentile(margin, [0, 5, 50, 95, 100]).tolist(),
            )

        rows.append(
            dict(
                samples=n,
                speed=v,
                condition=label,
                count=len(a),
                offset_error=np.percentile(
                    a[:, 1] - a[:, 0], [0, 5, 50, 95, 100]
                ).tolist(),
                assumed=score(a[:, 2:5]),
                electric=score(a[:, 5:]),
            )
        )
    return dict(
        clean_fine=clean,
        rows=rows,
        settings=SETTINGS,
        speeds=SPEEDS,
        meaning="Synthetic. Correct counts require strict wins. Paired conditions reuse noise.",
    )


def main(action, *args):
    if action == "trial":
        report(0, REPEATS, "paired noise draws")
        evidence("instruments", trials(*args[:4], int(args[4]), int(args[5])))
        verdict("diagnostic")
    elif action == "score":
        from rip_queue.parallel_reductions import parents

        packets, hashes = parents("pulse-receivers")
        result = reduce_trials(packets)
        evidence("timing", dict(result, inputs=hashes))
        verdict("diagnostic" if result["clean_fine"] else "gap")
    else:
        raise ValueError(action)


if __name__ == "__main__":
    main(*sys.argv[1:])
