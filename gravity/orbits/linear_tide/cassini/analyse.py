"""Reproduce the dated forecasts, shared calibration sensitivities and year deletions."""

import argparse
import csv
import json
from math import sqrt
from pathlib import Path
from statistics import mean
from .fit import (
    DATA,
    EARTH,
    NOMINAL,
    SPLIT,
    calibrate,
    independent_tags,
    load,
    mars_coefficient,
    metrics,
    pair,
    predict,
)


def write_csv(path, rows):
    with path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def diagnostics(data, modern=None, finer=None):
    rows = []
    mars, sd = mars_coefficient()

    def one(name, ds, options):
        h, s = pair(ds, **options)
        subset = [d for d in ds if d.kind == "range" and d.utc >= SPLIT]

        def summarise(label, sample):
            hv, sv = [[predict(d, p) for d in sample] for p in (h, s)]
            difference = independent_tags(sample, [v - w for v, w in zip(hv, sv)])
            rows.append(
                dict(
                    scenario=label,
                    **{"finite_" + k: v for k, v in metrics(sample, hv).items()},
                    **{"reference_" + k: v for k, v in metrics(sample, sv).items()},
                    max_abs_difference_m=max(map(abs, difference)),
                    rms_difference_m=sqrt(mean(v * v for v in difference))
                )
            )

        summarise(name, subset)
        if name == "DE421 nominal":
            for year in range(2011, 2015):
                summarise(str(year), [d for d in subset if d.utc.startswith(str(year))])
        return h, s

    h, s = one("DE421 nominal", data, {})
    scenarios = {
        "Free radio bias": dict(bias_sd=None),
        "Ordinary early least squares": dict(huber=None),
        "Range alone": dict(angles=False),
        "Additional solar GM": dict(columns=NOMINAL + ("solar_GM_1e-10",)),
        "Additional Earth-Moon barycentre state": dict(columns=NOMINAL + EARTH),
        "Additional trace-free Galactic tide": dict(
            columns=NOMINAL + ("galactic_Q27",)
        ),
        "Additional 77 us station group offset": dict(
            columns=NOMINAL + ("cable_group",)
        ),
    }
    free = {"Nominal": calibrate(data, columns=NOMINAL + ("lambda27",))["lambda27"]}
    for name, options in scenarios.items():
        one(name, data, options)
        alt = dict(options)
        alt["columns"] = alt.get("columns", NOMINAL) + ("lambda27",)
        free[name] = calibrate(data, **alt)["lambda27"]
    if modern:
        one("DE440s retrospective control", load(modern), {})
    if finer:
        one("DE421 fine operator grid", load(finer), {})
    deleted = {
        str(y): calibrate(data, columns=NOMINAL + ("lambda27",), omit_year=str(y))[
            "lambda27"
        ]
        for y in range(2004, 2011)
    }
    ys = list(deleted.values())
    jack = sqrt((len(ys) - 1) / len(ys) * sum((v - mean(ys)) ** 2 for v in ys))
    signed = []
    for d in data:
        hv, sv = predict(d, h), predict(d, s)
        signed.append(
            dict(
                utc=d.utc,
                record=d.label,
                kind=d.kind,
                role="calibration" if d.utc < SPLIT else "held out",
                observed_excess=d.observed,
                analysis_scale=d.scale,
                tag_multiplicity=d.multiplicity,
                finite=hv,
                reference=sv,
                finite_minus_observed=hv - d.observed,
                reference_minus_observed=sv - d.observed,
                finite_minus_reference=hv - sv,
            )
        )
    late = [d for d in data if d.kind == "range" and d.utc >= SPLIT]
    early = [d for d in data if d.kind == "range" and d.utc < SPLIT]
    # Propagate the external Mars uncertainty through separate early calibrations.
    spread = []
    for trial in [mars - sd, mars + sd]:
        p = calibrate(data, trial)
        spread.append(max(abs(predict(d, p) - predict(d, h)) for d in late))
    fit = dict(
        coefficient_unit="1e-27 s^-2",
        mars=mars,
        mars_published_error=sd,
        nominal_h=h,
        nominal_standard=s,
        early_only_free_coefficients=free,
        early_only_delete_calendar_year=deleted,
        early_year_jackknife_scale=jack,
        mars_minus_plus_one_error_max_forecast_change_m=spread,
        early_unfitted=metrics(early, [0.0] * len(early)),
        late_unfitted=metrics(late, [0.0] * len(late)),
        early_h=metrics(early, [predict(d, h) for d in early]),
        early_reference=metrics(early, [predict(d, s) for d in early]),
    )
    return rows, signed, fit


def figure(signed, out):
    import matplotlib.pyplot as plt
    from datetime import datetime

    rows = [r for r in signed if r["kind"] == "range"]
    dates = [datetime.fromisoformat(r["utc"]) for r in rows]
    div = datetime.fromisoformat(SPLIT)
    f, (ax, bx) = plt.subplots(
        2,
        1,
        sharex=True,
        figsize=(8.8, 5.7),
        height_ratios=[2, 1],
        layout="constrained",
    )
    ax.axhline(0, color="0.5", linewidth=0.7)
    ax.scatter(
        dates,
        [r["reference_minus_observed"] for r in rows],
        marker="o",
        facecolors="none",
        edgecolors="#16555e",
        s=18,
        linewidths=0.8,
        label="Zero extra tide",
    )
    ax.scatter(
        dates,
        [r["finite_minus_observed"] for r in rows],
        marker="+",
        color="#b65526",
        s=16,
        linewidths=0.7,
        label="Mars coefficient",
    )
    ax.set_yscale("symlog", linthresh=60)
    ax.set_yticks([-10000, -1000, -100, 0, 100, 1000])
    ax.set_yticklabels(["−10000", "−1000", "−100", "0", "100", "1000"])
    ax.set_ylabel("Prediction minus observation (m)")
    ax.set_title(
        "Cassini round-trip range after the early Saturn orbit fit", loc="left"
    )
    ax.legend(loc="lower right", ncols=2, fontsize=9)
    bx.axhline(0, color="0.5", linewidth=0.7)
    bx.scatter(dates, [r["finite_minus_reference"] for r in rows], s=9, color="#884c27")
    bx.set_ylabel("Mars minus zero\nextra tide (m)")
    bx.set_xlabel("Reception date (UTC)")
    for a in (ax, bx):
        a.axvline(div, color="0.30", linestyle="--", linewidth=1)
        a.grid(axis="y", alpha=0.2)
    ax.text(
        div,
        0.98,
        "  Held-out records",
        transform=ax.get_xaxis_transform(),
        va="top",
        fontsize=9,
    )
    f.savefig(out, dpi=160)
    plt.close(f)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--design", type=Path, default=DATA / "design-de421.csv")
    p.add_argument("--modern", type=Path)
    p.add_argument("--finer", type=Path)
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--plot", action="store_true")
    a = p.parse_args()
    a.out.mkdir(parents=True, exist_ok=True)
    scenarios, signed, fit = diagnostics(load(a.design), a.modern, a.finer)
    write_csv(a.out / "sensitivity.csv", scenarios)
    write_csv(a.out / "signed.csv", signed)
    (a.out / "fits.json").write_text(json.dumps(fit, indent=2, allow_nan=False) + "\n")
    if a.plot:
        figure(signed, a.out / "forecast.png")
