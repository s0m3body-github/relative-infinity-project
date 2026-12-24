"""Fit one common timing offset and score the held-out means and selected differences."""

import csv
from collections import defaultdict
from functools import lru_cache
from math import sqrt
from pathlib import Path
from statistics import mean

from .. import finite, reference
from ..analyse import acceptance_sensitivity
from ..apparatus import CAL
from .models import finite_trace, sample, standard_trace

HERE = Path(__file__).resolve().parent
TARGET = 1 / 400


def rms(values):
    return sqrt(mean(x * x for x in values))


@lru_cache(maxsize=1)
def measurements():
    data = defaultdict(dict)
    with (HERE / "measurements.csv").open() as f:
        for row in csv.DictReader(f):
            angle = float(row["angle_pi"])
            t = float(row["time_ns"])
            tick = round(t / 10) * 10
            if abs(t - tick) > 0.03:
                raise ValueError("Unexpected time-grid offset")
            key = row["figure"], angle, tick
            if row["branch"] in data[key]:
                raise ValueError("Repeated marker")
            data[key][row["branch"]] = float(row["photons_per_ns"])
    return dict(sorted(data.items()))


@lru_cache(maxsize=1)
def timing_scan():
    trace = standard_trace(1, 2048)
    calibration = [
        (t, x["all"])
        for (fig, a, t), x in measurements().items()
        if fig == "S1" and a == 1 and "all" in x and 12 <= t <= 388
    ]
    return {
        j / 4: rms(sample(trace, t - j / 4)[0] - obs for t, obs in calibration)
        for j in range(-40, 41)
    }


def fitted_delay():
    scan = timing_scan()
    return min(scan, key=lambda d: (scan[d], abs(d), d))


def rows(finite_steps=1024, standard_steps=1024, delay=None):
    if delay is None:
        delay = fitted_delay()
    records = []
    for (fig, a, t), obs in measurements().items():
        if not (12 <= t <= 388):
            continue
        split = "holdout"
        if fig == "2" and a in (1, 1.8):
            split = "duplicate"
        elif a == 1:
            split = "calibration_setting"
        window = "onset" if t < 50 else "interior" if t < 350 else "end"
        results = {}
        for name, model, steps in (
            ("finite", finite_trace, finite_steps),
            ("standard", standard_trace, standard_steps),
        ):
            for rule, apparatus in (
                ("nominal", CAL),
                ("acceptance", acceptance_sensitivity()),
            ):
                flux = sample(model(a, steps, apparatus), t - delay)
                results[name + "_" + rule] = (flux[0], flux[2] - flux[1])
        for j, observable in enumerate(("all", "e_minus_g")):
            if j == 0 and "all" in obs:
                value = obs["all"]
            elif j == 1 and "g" in obs and "e" in obs:
                value = obs["e"] - obs["g"]
            else:
                continue
            records.append(
                dict(
                    figure=fig,
                    angle_pi=a,
                    time_ns=t,
                    split=split,
                    window=window,
                    observable=observable,
                    observed=value,
                    **{k: v[j] for k, v in results.items()},
                )
            )
    return records


PREDICTORS = (
    "finite_nominal",
    "finite_acceptance",
    "standard_nominal",
    "standard_acceptance",
)


def grouped(records, fields):
    groups = defaultdict(list)
    for row in records:
        if row["split"] == "holdout":
            groups[tuple(row[k] for k in fields)].append(row)
    return [
        {
            **dict(zip(fields, settings, strict=True)),
            "points": len(group),
            **{p: rms(r[p] - r["observed"] for r in group) for p in PREDICTORS},
        }
        for settings, group in sorted(groups.items())
    ]


def write(name, data):
    with (HERE / name).open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=data[0], lineterminator="\n")
        w.writeheader()
        for r in data:
            w.writerow({k: f"{v:.9f}" if type(v) is float else v for k, v in r.items()})


def main():
    records = rows()
    write(
        "predictions.csv",
        [
            {**r, **{p + "_minus_measured": r[p] - r["observed"] for p in PREDICTORS}}
            for r in records
        ],
    )
    with (HERE.parent / "measurements.csv").open() as f:
        integrated = list(csv.DictReader(f))
    report = []
    for model, predict in (("finite", finite.predict), ("standard", reference.predict)):
        for rule, apparatus in (
            ("nominal", CAL),
            ("acceptance", acceptance_sensitivity()),
        ):
            predicted = [
                predict(float(r["angle_pi"]), apparatus=apparatus) for r in integrated
            ]
            report.append(
                {
                    "model": model,
                    "rule": rule,
                    **{
                        name: rms(
                            p[i] - float(row[name])
                            for p, row in zip(predicted, integrated, strict=True)
                        )
                        for i, name in enumerate(("all", "g", "e"))
                    },
                }
            )
    write("integrated_transfer.csv", report)
    angles = grouped(records, ("angle_pi", "observable"))
    write("by_angle.csv", angles)
    write("by_window.csv", grouped(records, ("window", "observable")))
    write(
        "timing_scan.csv",
        [{"delay_ns": d, "calibration_rmse": v} for d, v in timing_scan().items()],
    )
    print(
        "delay (ns)",
        fitted_delay(),
        "RMSE",
        timing_scan()[fitted_delay()],
        "zero",
        timing_scan()[0],
    )
    for ob in ("all", "e_minus_g"):
        print(
            ob,
            [
                (k, rms(r[k] for r in angles if r["observable"] == ob))
                for k in PREDICTORS
            ],
        )
    write("zero_delay.csv", grouped(rows(delay=0), ("observable",)))
    # Is the unconditioned interior sensitive to the one-decimal angle label?
    # Apply BOTH endpoints at each setting. No endpoint is chosen as a new prediction.
    sensitivity = []
    for a in sorted({r["angle_pi"] for r in records if r["split"] == "holdout"}):
        interior = [
            r
            for r in records
            if r["angle_pi"] == a
            and r["split"] == "holdout"
            and r["observable"] == "all"
            and r["window"] == "interior"
        ]
        entry = {"angle_pi": a}
        for key, shift in (
            ("minus_005pi", -0.05),
            ("labeled", 0),
            ("plus_005pi", 0.05),
        ):
            trace = standard_trace(a + shift, 1024)
            entry[key] = rms(
                sample(trace, r["time_ns"] - fitted_delay())[0] - r["observed"]
                for r in interior
            )
        sensitivity.append(entry)
    write("angle_sensitivity.csv", sensitivity)
    refined = rows(2048, 2048)
    for k in PREDICTORS:
        print(
            "max refinement change",
            k,
            max(abs(a[k] - b[k]) for a, b in zip(records, refined, strict=True)),
        )
    print(
        "max model distance",
        max(abs(r["finite_nominal"] - r["standard_nominal"]) for r in records),
    )


if __name__ == "__main__":
    main()
