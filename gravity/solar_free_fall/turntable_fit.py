"""Fit the released turntable torques with run offsets, drifts and a solar force template."""

import argparse
import csv
from pathlib import Path

import numpy as np
from scipy.stats import t as student

HERE = Path(__file__).resolve().parent


def run_fit(a, exponent, trim):
    # Each run has an independent complex offset and time slope. Projecting
    # both the observations and the template gives the joint least-squares fit.
    records = a[a["misfit_over_thermal"] < 3.77]
    torque = records["torque_cos_Nm"] + 1j * records["torque_sin_Nm"]
    if trim:
        from scipy.signal import detrend

        residual = torque.copy()
        for n in np.unique(records["run"]):
            sel = records["run"] == n
            residual[sel] = detrend(torque[sel])
        coords = np.column_stack((residual.real, residual.imag))
        low, high = np.percentile(coords, [5, 95], axis=0, method="hazen")
        sel = np.all((coords > low) & (coords < high), axis=1)
        records, torque = records[sel], torque[sel]
    calibration = 1e15 * np.exp(1j * np.deg2rad(53.69)) / (0.9958 * 0.01936 * 0.01885)
    y = np.conj(torque * records["polarity"] * calibration)
    x = (records["basis_1"] + 1j * records["basis_2"]) / records[
        "distance_au"
    ] ** exponent
    run_id = records["run"]
    for n in np.unique(run_id):
        sel = run_id == n
        d = records["day"][sel]
        drift = np.column_stack((np.ones(len(d)), d - d.mean()))
        for vector in (y, x):
            vector[sel] -= drift @ np.linalg.lstsq(drift, vector[sel], rcond=None)[0]
    information = np.vdot(x, x).real
    amplitude = np.vdot(x, y) / information
    scores = np.conj(x) * (y - amplitude * x)
    blocks = np.array([scores[run_id == n].sum() for n in np.unique(run_id)])
    groups = len(blocks)
    assert abs(blocks.sum()) < 1e-8
    # Cluster sandwich with the G/(G-1) correction; the two component fits
    # have orthogonal columns and equal information in the complex model.
    se = np.sqrt(groups / (groups - 1) * sum(blocks.real**2)) / information
    critical = student.ppf(0.975, groups - 1)
    return [
        len(records),
        groups,
        amplitude.real,
        se,
        amplitude.real - critical * se,
        amplitude.real + critical * se,
        amplitude.imag,
    ]


def run(output):
    a = np.genfromtxt(HERE / "turntable.csv", delimiter=",", names=True)
    output.mkdir(exist_ok=True, parents=True)
    with (output / "torque_fits.csv").open("w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow("fit n runs sun_fm_s2 cluster_se lo95 hi95 quadrature_fm_s2".split())
        for name, exponent, trim in [
            ("solar_r_minus_3", 3, False),
            ("constant_solar_amplitude", 0, False),
            ("solar_r_minus_3_trimmed", 3, True),
        ]:
            n, g, *v = run_fit(a, exponent, trim)
            w.writerow([name, n, g, *[f"{s:.6f}" for s in v]])


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--output", type=Path, default=HERE)
    run(p.parse_args().output)
