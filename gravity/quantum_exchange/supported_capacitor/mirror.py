"""Evaluate fixed-position and quasistatic capacitance on the micromirror voltage sweep."""

import argparse
import itertools
import re
import subprocess
from pathlib import Path
from tempfile import TemporaryDirectory
from xml.etree import ElementTree as ET

import numpy as np
from scipy.integrate import trapezoid

from foundations.local_dynamics.phase_carrier.study import save, table

from ..measured_response.extract import verify, write

HERE = Path(__file__).resolve().parent
DIGEST = "8d72be89b72e6e7c1cdd6d25773ac6d2ab5da55ba5b541e45cd346d2ecb34726"


def extract(pdf, out):
    verify(pdf, DIGEST)
    out.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory() as tmp:
        svg = Path(tmp) / "mirror.svg"
        subprocess.run(
            ["pdftocairo", "-svg", "-f", "11", "-l", "11", pdf, svg], check=True
        )
        paths = ET.parse(svg).findall(".//{*}path")
    curves = []
    for path in paths:
        if path.get("stroke-width") != "2.000025":
            continue
        pts = np.array(
            [float(i) for i in re.findall(r"-?\d+(?:\.\d+)?", path.get("d"))]
        ).reshape(-1, 2)
        if len(pts) > 2:
            curves.append(pts.T)
    assert len(curves) == 7 and len(curves[0][0]) == 7
    x, y = curves[0]
    v = (x - 54.749291) / (380.248604 - 54.749291)
    displacement = 20 + (277.502318 - y) * 80 / (277.502318 - 23.249320)
    write(
        out / "mirror_optical.csv",
        ["normalized_bias", "center_nm"],
        zip(v, displacement),
    )
    electrical = []
    for i, (x, y) in enumerate(curves[1:], 1):
        assert len(x) == 59
        v = (x - 454.317687) / (779.817001 - 454.317687)
        cap = 5.22 + (277.502318 - y) * 0.08 / (277.502318 - 51.501466)
        electrical.extend((i, a, b) for a, b in zip(v, cap))
    write(
        out / "mirror_electrical.csv",
        ["sweep", "normalized_bias", "capacitance_pF"],
        electrical,
    )


def model(shape, x, d):
    a = x / d
    if shape == "linear":
        return a
    if shape == "piston":
        return 1 / (1 - a)
    if shape == "parabolic":
        return -np.log1p(-a) / a
    return np.arctanh(np.sqrt(a)) / np.sqrt(a)


def run(out):
    out.mkdir(parents=True, exist_ok=True)
    optical = table(HERE / "data/mirror_optical.csv")
    v, x = np.array(
        [[float(r["normalized_bias"]), float(r["center_nm"])] for r in optical]
    ).T
    rows = table(HERE / "data/mirror_electrical.csv")
    sweeps = np.array(
        [
            [
                [float(r["normalized_bias"]), float(r["capacitance_pF"])]
                for r in rows
                if int(r["sweep"]) == i
            ]
            for i in range(1, 7)
        ]
    )
    ve = sweeps[0, :, 0]
    assert np.all(sweeps[:, :, 0] == ve) and ve[-1] < v[-1] and ve[-1] > v[-2]
    # Stay inside both plotted voltage domains for the last segment.
    x[-1] = np.interp(ve[-1], v, x)
    v[-1] = ve[-1]
    segment_means = []
    for _, readings in sweeps.transpose(0, 2, 1):
        values = [readings[0]]
        for a, b in itertools.pairwise(v):
            grid = np.r_[a, ve[(ve > a) & (ve < b)], b]
            values.append(trapezoid(np.interp(grid, ve, readings), grid) / (b - a))
        segment_means.append(values)
    observed = np.array(segment_means)
    preds = []
    params = []
    # Effective dielectric thickness of silicon oxide uses nominal relative permittivity 3.9.
    d = 350 + 50 / 3.9
    nodes, weights = np.polynomial.legendre.leggauss(32)
    eps_area = 8.8541878128e-12 * np.pi * (30e-6) ** 2
    geometry_scores = []
    for shape in ["piston", "parabolic", "clamped", "linear"]:
        at_node = model(shape, x, d)
        for probe in ["frozen", "quasistatic"]:
            if probe == "quasistatic":
                intervals = np.diff(v * at_node) / np.diff(v)
            else:
                xx = (x[:-1, None] + x[1:, None]) / 2 + np.diff(x)[:, None] * nodes / 2
                intervals = model(shape, xx, d) @ weights / 2
            basis = np.r_[at_node[0], intervals]
            if shape != "linear":
                gain_disk_pF = eps_area * 1e21 / d
                increments = gain_disk_pF * (basis[1:] - basis[0])
                residual = 1000 * (
                    increments[None, :] - (observed[:, 1:] - observed[:, :1])
                )
                geometry_scores.append(
                    {
                        "shape": shape,
                        "probe": probe,
                        "intervals": 6,
                        "sweeps": 6,
                        "rms_fF": np.sqrt(np.mean(residual**2)),
                        "mean_fF": np.mean(residual),
                        "last_geometric_increment_fF": 1000
                        * gain_disk_pF
                        * (at_node[-1] - at_node[0]),
                    }
                )
            for n in (1, 2):
                train = slice(0, n + 1)
                baseline, gain = np.linalg.lstsq(
                    np.stack([np.ones_like(basis), basis], axis=1)[train],
                    observed.mean(axis=0)[train],
                    rcond=None,
                )[0]
                prediction = baseline + gain * basis
                error = prediction[None, n + 1 :] - observed[:, n + 1 :]
                params.append(
                    {
                        "shape": shape,
                        "probe": probe,
                        "calibration_intervals": n,
                        "baseline_pF": baseline,
                        "gain_pF": gain,
                        "heldout_points": error.size,
                        "rms_fF": 1000 * np.sqrt(np.mean(error**2)),
                        "mean_fF": 1000 * np.mean(error),
                    }
                )
                for j in range(1, len(v)):
                    for s in range(6):
                        preds.append(
                            {
                                "shape": shape,
                                "probe": probe,
                                "calibration_intervals": n,
                                "interval": j,
                                "sweep": s + 1,
                                "bias_low": v[j - 1],
                                "bias_high": v[j],
                                "center_low_nm": x[j - 1],
                                "center_high_nm": x[j],
                                "calibration": j <= n,
                                "observed_pF": observed[s, j],
                                "predicted_pF": prediction[j],
                                "minus_observed_fF": 1000
                                * (prediction[j] - observed[s, j]),
                            }
                        )
    save(out / "mirror_predictions.csv", preds)
    save(out / "mirror_scores.csv", params)
    save(out / "mirror_absolute_scores.csv", geometry_scores)
    # A geometry-only upper bound under the assumed single disk, and its
    # counterpart after integrating a quasistatic differential capacitance.
    records = []
    for s, (_, c) in enumerate(sweeps.transpose(0, 2, 1), 1):
        records.append(
            {
                "sweep": s,
                "last_center_nm": x[-1],
                "frozen_increment_fF": 1000 * (c[-1] - c[0]),
                "quasistatic_inferred_increment_fF": 1000
                * (trapezoid(c - c[0], ve) / ve[-1]),
                "disk_upper_bound_fF": eps_area * 1e24 * (1 / (d - x[-1]) - 1 / d),
                "vacuum_only_upper_bound_fF": eps_area
                * 1e24
                * (1 / (350 - x[-1]) - 1 / 350),
            }
        )
    save(out / "mirror_geometry.csv", records)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--extract", type=Path)
    p.add_argument("--out", type=Path, default=Path("build/supported-capacitor"))
    a = p.parse_args()
    if a.extract:
        extract(a.extract, a.out)
    else:
        run(a.out)
