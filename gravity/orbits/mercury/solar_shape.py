"""Fit the solar quadrupole on early ranges with an independent helioseismic prior."""

import argparse
import csv
import json
from pathlib import Path

import numpy as np

from .ranges import C
from .tracking import SPLIT, run


def calibrated_shape(nominal, lower, upper):
    tables = []
    for folder in (nominal, lower, upper):
        with (folder / "ranges.csv").open() as f:
            tables.append([r for r in csv.DictReader(f) if r["utc"] < SPLIT])
    labels = [r["utc"] for r in tables[0]]
    assert all([r["utc"] for r in tab] == labels for tab in tables)
    centers = [json.loads((d/"summary.json").read_text())["solar_J2"] for d in (nominal, lower, upper)]
    central, low, high = centers
    width = (high-low)/2
    assert abs((low+high)/2-central) < 1e-20 and width > 0
    r0, rm, rp = [np.array([float(r["gr_minus_observed_m"]) for r in table]) for table in tables]
    slope = (rp-rm)/2
    # One range per pass. The nominal weight combines receiver noise and station delay.
    # A unit change in z costs one squared error in the independent helioseismic prior.
    pass_error_m = C*500*1e-9*np.hypot(7, 2)
    z = -(slope @ r0) / (slope @ slope + pass_error_m**2)
    return central + width*z, dict(helioseismic_center=central, helioseismic_se=width,
        prior_shift_in_se=float(z), pass_weight_m=pass_error_m, training_count=len(labels),
        max_non_linearity_of_two_endpoints_m=float(max(abs((rp+rm)/2-r0))))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("nominal", "lower", "upper", "input", "kernels", "out"):
        p.add_argument("--"+name, type=Path, required=True)
    args = p.parse_args()
    j2, record = calibrated_shape(args.nominal, args.lower, args.upper)
    expected = json.loads((args.nominal/"summary.json").read_text())
    run(args.kernels, args.input, args.out, expected["forcing_spacing_days"],
        expected["integration_step_limit_days"], j2, expected["background"], True, False)
    (args.out/"solar_shape.json").write_text(json.dumps(dict(solar_J2=j2, **record), indent=2)+"\n")
