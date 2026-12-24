"""Reconstruct the repeated 2S–6P settings from the dated MPQ fluorescence scans."""

import argparse
import csv
import io
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from zipfile import ZipFile

import numpy as np
from scipy.optimize import least_squares
from scipy.special import wofz

GROUPS = ("G1A", "G1B", "G1C", "G7A", "G7B")
BLIND = {"6P12": 730690112637283.8, "6P32": 730690517829994.8}
ROOT_PI = np.sqrt(np.pi)
ROOT_TWO = np.sqrt(2)


def table(archive, path):
    with archive.open(path) as f:
        return list(csv.DictReader(io.TextIOWrapper(f, encoding="utf-8-sig")))


def profile(x, p):
    baseline, area, center, sigma, gamma = p
    z = (x - center + 1j * gamma) / (sigma * ROOT_TWO)
    w = wofz(z)
    dw = -2 * z * w + 2j / ROOT_PI
    norm = 1 / (sigma * ROOT_TWO * ROOT_PI)
    value = norm * w.real
    dx = norm * dw / (sigma * ROOT_TWO)
    jac = np.column_stack(
        (
            np.ones(len(x)),
            value,
            -area * dx.real,
            -area * norm * (w + dw * z).real / sigma,
            -area * dx.imag,
        )
    )
    return baseline + area * value, jac


def center_fit(x, y):
    """Five-parameter Voigt in MHz with Poisson weights and absolute counting errors."""
    x = np.asarray(x) / 1e6
    y = np.asarray(y, dtype=float)
    if np.min(y) <= 0 or len(x) < 6:
        return None
    error = np.sqrt(y)
    base = np.percentile(y, 8)
    peak = max(y) - base
    params = [base, peak * 10, x[np.argmax(y)], 2.0, 3.0]
    # Cache the shape and Jacobian at the current iterate.
    last = None

    def evaluate(p):
        nonlocal last
        if last is None or not np.array_equal(last[0], p):
            curve, jac = profile(x, p)
            last = (p.copy(), (curve - y) / error, jac / error[:, None])
        return last

    fit = least_squares(
        lambda p: evaluate(p)[1],
        params,
        jac=lambda p: evaluate(p)[2],
        bounds=([-np.inf, 0, -30, 0.035, 0.01], [np.inf, np.inf, 30, 30, 30]),
        x_scale="jac",
        ftol=2e-8,
        xtol=2e-8,
        gtol=2e-8,
        max_nfev=100,
    )
    if not fit.success:
        return None
    inv = np.linalg.pinv(fit.jac)
    sigma = float(np.linalg.norm(inv[2]))
    return float(fit.x[2] * 1e6), sigma * 1e6


def columns(archive, path, field):
    rows = table(archive, path)
    x = np.array([float(r[field]) for r in rows])
    counts = np.array(
        [[float(r[f"Ch{d}D{i}"]) for d in (0, 1) for i in range(1, 17)] for r in rows]
    )
    return x, counts.T


def intercept(speed, points):
    values = np.asarray(points)
    if len(points) < 3:
        return None
    design = np.column_stack((np.ones(len(speed)), speed)) / values[:, 1, None]
    inv = np.linalg.pinv(design)
    return float(inv[0] @ (values[:, 0] / values[:, 1])), float(np.linalg.norm(inv[0]))


def weighted(values):
    y, se = np.asarray(values).T
    w = 1 / se**2
    mean = np.average(y, weights=w)
    chi = sum(w * (y - mean) ** 2) / max(1, len(y) - 1)
    return mean, 1 / np.sqrt(sum(w)), chi


def reduce_group(task):
    path, group = task
    with ZipFile(path) as archive:

        def metadata(suffix):
            return table(archive, f"{group}/Metadata/{group}_{suffix}.csv")

        scans = metadata("scans")
        cycles = {r["FCUID"]: r for r in metadata("fcs")}
        masks = defaultdict(set)
        for r in metadata("scans_valid_main_analysis_mask"):
            if r["Value"] == "True":
                masks[r["ScanUID"]].add(
                    16 * int(r["MCSchannelID"][-1]) + int(r["DelayID"]) - 1
                )
        velocities = table(archive, f"{group}/DelayVels/{group}_delay_vels.csv")
        speed = np.array([float(r["V_Mean"]) for r in velocities])
        rms = np.array([float(r["V_RMS"]) for r in velocities])
        corrections = np.tile(-730690e9 * rms**2 / (2 * 299792458**2), 2)
        for model, factor in (("BM", 1.00218), ("LFS", 1.00109)):
            freq, counts = columns(
                archive, f"{group}/Sim/{group}_{model}_offset_sim.csv", "Detuning"
            )
            fits = [center_fit(freq, y) for y in counts]
            corrections += factor * np.array([r[0] for r in fits])
        measurements = []
        fit_count = 0
        failed = 0
        for scan in scans:
            mask = masks[scan["ScanUID"]]
            if not mask:
                continue
            cycle = scan["dfScans_ExpParams_FCUID"]
            no = scan["dfScans_ScanDID"]
            freq, counts = columns(
                archive, f"{group}/Exp/{group}_{cycle}_{no}_exp.csv", "Freq_Blind"
            )
            results = []
            for detector in (0, 1):
                points = []
                speeds = []
                for i in range(16):
                    channel = 16 * detector + i
                    if channel not in mask:
                        continue
                    fit = center_fit(freq, counts[channel])
                    if fit is None:
                        failed += 1
                        continue
                    fit_count += 1
                    points.append((fit[0] - corrections[channel], fit[1]))
                    speeds.append(speed[i])
                results.append(intercept(speeds, points))
            if any(r is not None for r in results):
                measurements.append((cycle, *results))
    paired = [(a[0], b[0]) for _, a, b in measurements if a and b]
    correlation = (
        float(np.corrcoef(np.asarray(paired).T)[0, 1]) if len(paired) > 1 else 0
    )
    combined = defaultdict(list)
    for cycle, a, b in measurements:
        if a and b:
            cov = correlation * a[1] * b[1]
            w = (b[1] ** 2 - cov) / (a[1] ** 2 + b[1] ** 2 - 2 * cov)
            mean = w * a[0] + (1 - w) * b[0]
            se = np.sqrt(
                w * w * a[1] ** 2 + (1 - w) ** 2 * b[1] ** 2 + 2 * w * (1 - w) * cov
            )
        else:
            mean, se = a or b
        combined[cycle].append((mean, se))
    rows = []
    for cycle, values in combined.items():
        mean, se, chi = weighted(values)
        c = cycles[cycle]
        ref = (BLIND[c["FS"]] + mean) * float(c["DeltafTofCs"])
        rows.append(
            {
                "group": group,
                "cycle": cycle,
                "date": c["MeasDate"],
                "scans": len(values),
                "raw_hz": mean,
                "cesium_correction_hz": ref,
                "corrected_hz": mean + ref,
                "counting_se_hz": se,
                "chi2_dof": chi,
                "scaled_se_hz": se * np.sqrt(max(1, chi)),
                "detector_correlation": correlation,
            }
        )
    return rows, (group, len(scans), len(measurements), len(paired), fit_count, failed)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path, help="The inner condensed dataset ZIP")
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--workers", type=int, default=5)
    args = parser.parse_args()
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        output = list(pool.map(reduce_group, [(args.archive, g) for g in GROUPS]))
    args.out.parent.mkdir(parents=True, exist_ok=True)
    with args.out.open("w", newline="") as file:
        writer = csv.DictWriter(file, fieldnames=output[0][0][0], lineterminator="\n")
        writer.writeheader()
        for records, counts in output:
            writer.writerows(records)
            print(*counts)
