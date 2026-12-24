"""Score the fixed contacts at all previously used detector settings."""

import argparse
import json
from pathlib import Path
from ..material_channels import model, measurements, n3, study as earlier
from .contact import DATA


def trial(count, kind, calibrated_count, method):
    g = measurements.calibration(calibrated_count, kind, method)
    r = earlier.trial(count, kind, g)
    detail = {}
    for name in ("s-over-p", "p-over-total", "p-total"):
        report = measurements.williams_ratios(name, kind, count, g)
        detail[name] = dict(
            metrics=report["metrics"],
            standard_metrics=report["standard"]["metrics"],
            points=report["comparison"]["points"],
        )
    r["direct_ratios"] = detail
    return r


def run(count, folder):
    summary = {}
    for kind in model.DIPOLE_CONTACTS:
        methods = ["joint", "historical"] if kind == "elastic-mixed" else ["joint"]
        combinations = [
            (n, m) for n in ([34, 36] if count == 36 else [34]) for m in methods
        ]
        for calibrated, method in combinations:
            key = f"{kind}-at{calibrated}" + (
                "-historical" if method == "historical" else ""
            )
            r = trial(count, kind, calibrated, method)
            r["strength_calibration"] = method
            if method == "historical":
                for report in (r["n3_angles"], r["n3_totals"]):
                    report["material_calibration"][
                        "method"
                    ] = "median of 25 increasing-branch central inversions"
            (folder / f"trial{count}-{key}.json").write_text(
                json.dumps(r, indent=2, allow_nan=False) + "\n"
            )
            a = next(q for q in r["williams1981"]["summed"] if q["angle"] == 100)
            points = r["direct_ratios"]["s-over-p"]["points"]
            ratio = next(q for q in points if q["setting"] == "100 deg")
            summary[key] = dict(
                strength=r["g"],
                count100=a,
                ratio100=ratio,
                orbitals100=n3.detector(count, kind, r["g"], 100),
                integrals=n3.totals(count, kind, r["g"]),
                within50=sum(abs(q["finite_bars"]) <= 2 for q in r["mixture50"]),
                widths={
                    k: sum(abs(q["finite_printed_widths"]) <= 1 for q in rows)
                    for k, rows in r["williams1981"].items()
                },
                ratio_scores={k: v["metrics"] for k, v in r["direct_ratios"].items()},
                controls=r["controls"],
                n3_angles=r["n3_angles"]["metrics"],
                n3_totals=r["n3_totals"]["metrics"],
                common_n3_scale=r["n3_common_scale"],
                quadrature_change=r["n3_max_quadrature_difference"],
            )
            model.wave_model.cache_clear()
    (DATA / f"results{count}.json").write_text(
        json.dumps(summary, indent=2, allow_nan=False) + "\n"
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("count", type=int)
    p.add_argument("folder", type=Path)
    a = p.parse_args()
    run(a.count, a.folder)
