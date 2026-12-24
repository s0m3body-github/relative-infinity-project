"""Collect repeated orbital fits on the same station records and retain both signed errors."""

import argparse
import csv
import json
from pathlib import Path


def read_fit(path):
    with (path / "ranges.csv").open() as f:
        rows = list(csv.DictReader(f))
    return rows, json.loads((path / "summary.json").read_text())


def collect(nominal, shape, controls, out):
    rows, summary = read_fit(nominal)
    keys = [(r["utc"], r["transmit"], r["receive"], r["split"]) for r in rows]
    assert len(set(keys)) == len(keys) == 813
    columns = ["utc", "transmit", "receive", "split", "observed_roundtrip_s",
               "de430_roundtrip_s", "hajduch_roundtrip_s", "gr_roundtrip_s",
               "linear_clock_roundtrip_s", "fitted_beta_roundtrip_s",
               "de421_minus_observed_m", "de430_minus_observed_m", "de440s_minus_observed_m",
               "hajduch_minus_observed_m", "gr_minus_observed_m", "hajduch_minus_gr_m",
               "linear_clock_minus_observed_m", "fitted_beta_minus_observed_m"]
    table = [{k: r[k] for k in columns} for r in rows]
    summary["sensitivity"] = {}
    for label, path in [("fitted solar shape", shape), *controls]:
        other, record = read_fit(path)
        assert keys == [(r["utc"], r["transmit"], r["receive"], r["split"]) for r in other]
        summary["sensitivity"][label] = {
            k: record[k] for k in ("solar_J2", "background", "asteroid_count", "forcing_spacing_days",
                                   "integration_step_limit_days", "hajduch", "linear_clock", "fitted_beta")
            if k in record}
        summary["sensitivity"][label]["max_change_in_fixed_prediction_m"] = max(
            abs(float(r["hajduch_minus_observed_m"])-float(v["hajduch_minus_observed_m"]))
            for r, v in zip(rows, other, strict=True))
        if label == "fitted solar shape":
            summary["shape_calibration"] = json.loads((path/"solar_shape.json").read_text())
            for r, v in zip(table, other, strict=True):
                for k in ("hajduch_minus_observed_m", "gr_minus_observed_m", "hajduch_minus_gr_m"):
                    r["fitted_shape_"+k] = v[k]
    out.mkdir(parents=True, exist_ok=True)
    with (out/"ranges.csv").open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=table[0].keys())
        writer.writeheader()
        writer.writerows(table)
    (out/"summary.json").write_text(json.dumps(summary, indent=2)+"\n")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for key in ("nominal", "shape", "out"):
        p.add_argument("--"+key, type=Path, required=True)
    p.add_argument("--control", nargs=2, action="append", default=[], metavar=("NAME", "DIRECTORY"))
    args = p.parse_args()
    collect(args.nominal, args.shape, [(n, Path(d)) for n, d in args.control], args.out)
