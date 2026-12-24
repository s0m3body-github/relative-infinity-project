"""Compare the archived phase-space maps with a pulse prediction fixed on Fig. 3a."""

import argparse
import csv
from itertools import combinations
from pathlib import Path

import numpy as np
from scipy.optimize import curve_fit
from scipy.special import eval_laguerre

HERE = Path(__file__).resolve().parent
GRID = np.arange(-19, 20) / 10
R2 = GRID[:, None] ** 2 + GRID[None, :] ** 2
QUANTUM_J = 6.62607015e-34 * 5.740e9


def write(path, rows):
    with path.open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def gaussian_params(x, y, positive):
    def shape(x, amp, centre, width, baseline):
        return amp * np.exp(-0.5 * ((x - centre) / width) ** 2) + baseline

    start = [np.ptp(y), 0, 0.5, min(y) if positive else max(y)]
    params, _ = curve_fit(
        shape,
        x,
        y,
        p0=start,
        bounds=(
            [0 if positive else -np.inf, min(x), -np.inf, -np.inf],
            [np.inf, max(x), np.inf, np.inf],
        ),
    )
    return params


def basis(method, width, cutoff):
    # Wigner vacuum parity has sigma_beta=1/2. Vacuum chi has sigma_nu=1.
    u = R2 / width**2
    columns = [
        np.exp(-0.5 * u)
        * eval_laguerre(n, u)
        * ((-1) ** n if method == "Wigner" else 1)
        for n in range(cutoff + 1)
    ]
    return np.stack(columns, axis=-1)


def maps_and_basis(d, method, cutoff=5):
    if method == "Wigner":
        params = np.array(
            [
                gaussian_params(x, y[:, 0] - y[:, 1], True)
                for x, y in zip(d["w_x"], d["w_cal"], strict=True)
            ]
        )
        freq = d["w_count"] / d["w_reps"][:, None, None, None, None]
        signal = freq[..., 0] - freq[..., 1]
        amp, _, widths, offsets = params.T
        values = (signal - offsets[:, None, None, None]) / amp[:, None, None, None]
    else:
        amp, centre, width, cal_offset = gaussian_params(GRID, d["c_cal"], False)
        params = np.array([[amp, centre, width, cal_offset]])
        freq = d["c_count"] / d["c_reps"][:, None, None, None, None]
        imag_offset = freq[..., 1].mean((1, 2))
        values = (freq[..., 0] - imag_offset[:, None, None, :]) / amp
        widths = [width] * len(values)
    values = np.mean([np.rot90(values, k, (1, 2)) for k in range(4)], axis=0)
    return values, np.array([basis(method, w, cutoff) for w in widths]), params


def populations(design, measured):
    """Least squares on the probability simplex. Enumerate its small faces."""
    m = design.shape[-1]
    a = design.reshape(-1, m)
    y = measured.ravel()
    best = np.inf
    for size in range(1, m + 1):
        for subset in combinations(range(m), size):
            origin = a[:, subset[0]]
            diff = a[:, subset[1:]] - origin[:, None]
            coefs = np.linalg.lstsq(diff, y - origin, rcond=None)[0]
            local = np.r_[1 - coefs.sum(), coefs]
            if min(local) < -1e-12:
                continue
            residual = np.mean((origin + diff @ coefs - y) ** 2)
            if residual < best:
                best = residual
                p = np.zeros(m)
                p[list(subset)] = local
    assert np.isclose(p.sum(), 1) and np.min(p) >= -1e-12
    return p, np.sqrt(best)


def timing():
    other = HERE.parent / "detuning"
    saved = np.genfromtxt(
        other / "results/chevron_transfer.csv", names=True, delimiter=","
    )
    ref = saved[saved["nominal_detuning_MHz"] == 0].item()
    f, f_se = ref[2:4]
    raw = np.loadtxt(other / "data/swap_counts.csv", skiprows=1, delimiter=",")
    raw = raw[np.isclose(raw[:, 0], 0.47)]
    t = raw[:, 1]
    phase = 2 * np.pi * f * t / 1000
    env = np.exp(-t / 1500)
    a = np.c_[np.ones_like(t), t / 1000, env * np.cos(phase), env * np.sin(phase)]
    coeff = np.linalg.lstsq(a, raw[:, 2:].mean(axis=1) / 200, rcond=None)[0]
    edge = -np.arctan2(coeff[-1], coeff[-2]) / (2 * np.pi * f / 1000)
    return f, f_se, edge


def predictions(f, edge):
    q = np.sin(np.pi * f * np.sqrt([1, 2]) * (np.array([30, 20]) + edge) / 1000) ** 2
    q1, q2 = q
    return [np.array([1 - q1, q1]), np.array([1 - q1, q1 * (1 - q2), q1 * q2])]


def run(out):
    out.mkdir(parents=True, exist_ok=True)
    f, f_se, edge = timing()
    print(
        f"Rate {f:.6f} ({f_se:.6f}) MHz; phase-equivalent extra duration {edge:.5f} ns"
    )
    pred = predictions(f, 0)
    rows, sensitivity, calibration = [], [], []
    profiles, forecasts, overlaps = [], [], []
    for name, extra in [("square", 0), ("same_edge_both", edge)]:
        for target, p in enumerate(predictions(f, extra), 1):
            rate_change = (
                predictions(f + f_se, extra)[target - 1]
                - predictions(f - f_se, extra)[target - 1]
            ) / 2
            forecasts.append(
                {
                    "timing": name,
                    "target": target,
                    "rate_MHz": f,
                    "extra_ns": extra,
                    "p_target": p[-1],
                    "p_rate_se_only": abs(rate_change[-1]),
                    "mean_rate_se_only": abs(rate_change @ np.arange(len(p))),
                    "mean_n": p @ np.arange(len(p)),
                    "mean_J": QUANTUM_J * (p @ np.arange(len(p))),
                }
            )
    with np.load(HERE / "data/fig3c_counts.npz") as d:
        for method in ["Wigner", "characteristic"]:
            obs, b, cal = maps_and_basis(d, method)
            for i, (amp, ctr, sig, ofs) in enumerate(cal):
                calibration.append(
                    {
                        "method": method,
                        "index": i + 1,
                        "amplitude": amp,
                        "centre": ctr,
                        "width": abs(sig),
                        "offset": ofs,
                    }
                )
            mean_b, mean_obs = b.mean(0), obs.mean(0)
            for j in [0, 1, 2]:
                y = mean_obs[..., j]
                a = mean_b[..., : j + 1]
                p, rms = populations(a, y)
                levels = np.arange(len(p))
                jk = []
                for i in range(len(b)):
                    keep = np.arange(len(b)) != i
                    pj, _ = populations(
                        b[keep].mean(0)[..., : j + 1], obs[keep].mean(0)[..., j]
                    )
                    jk.append([pj[-1], pj @ levels])
                se = np.sqrt(len(b) - 1) * np.std(jk, axis=0)
                ideal = pred[j - 1] if j else np.ones(1)
                rows.append(
                    {
                        "method": method,
                        "target": j,
                        "p0": p[0],
                        "p1": p[1] if j else 0,
                        "p2": p[2] if j == 2 else 0,
                        "p_target": p[-1],
                        "target_block_se": se[0],
                        "mean_n": p @ levels,
                        "mean_block_se": se[1],
                        "mean_J": QUANTUM_J * (p @ levels),
                        "origin": y[19, 19],
                        "origin_block_se": np.std(obs[:, 19, 19, j], ddof=1)
                        / np.sqrt(len(b)),
                        "ideal_origin": (a @ ideal)[19, 19],
                        "fit_rms": rms,
                        "forecast_rms": np.sqrt(np.mean((a @ ideal - y) ** 2)),
                    }
                )
                # In both representations the physical area and overlap prefactor
                # combine to dx²/(pi sigma²) on the acquisition grid.
                widths = (
                    cal[:, 2] if method == "Wigner" else np.repeat(cal[0, 2], len(b))
                )
                weight = (0.1 / widths) ** 2 / np.pi
                measured_overlap = weight * np.sum(obs[..., j] * b[..., j], axis=(1, 2))
                ideal_overlap = weight * np.sum(b[..., j] ** 2, axis=(1, 2))
                low_sector = weight * np.sum(
                    obs[..., j] * b[..., : j + 1].sum(axis=-1), axis=(1, 2)
                )
                overlaps.append(
                    {
                        "method": method,
                        "target": j,
                        "finite_map_overlap": measured_overlap.mean(),
                        "sum_overlaps_0_to_target": low_sector.mean(),
                        "block_se": measured_overlap.std(ddof=1) / np.sqrt(len(b)),
                        "perfect_target_same_grid": ideal_overlap.mean(),
                    }
                )
                if j == 0:
                    continue
                for choice, cutoff, mask in [
                    ("full", j, np.ones_like(R2, dtype=bool)),
                    ("full_plus_one", j + 1, np.ones_like(R2, dtype=bool)),
                    ("diagonal_to_five", 5, np.ones_like(R2, dtype=bool)),
                    ("inner_disk", j, R2 <= 1.5**2),
                    (
                        "alternating_grid",
                        j,
                        np.indices(R2.shape)[0] % 2 + np.indices(R2.shape)[1] % 2 == 0,
                    ),
                ]:
                    ps, err = populations(mean_b[mask, : cutoff + 1], y[mask])
                    sensitivity.append(
                        {
                            "method": method,
                            "target": j,
                            "variant": choice,
                            "cutoff": cutoff,
                            "p_target": ps[j],
                            "mean_n": ps @ np.arange(cutoff + 1),
                            "rms": err,
                        }
                    )
                if method == "characteristic":
                    amp, _, _, ofs = cal[0]
                    contrast = ((d["c_contrast"][:, j] - ofs) / amp).max()
                    pc, err = populations(a, y / contrast)
                    sensitivity.append(
                        {
                            "method": method,
                            "target": j,
                            "variant": "line_contrast",
                            "cutoff": j,
                            "p_target": pc[j],
                            "mean_n": pc @ levels,
                            "rms": err,
                        }
                    )
                radius = np.sqrt(R2)
                for k in range(14):
                    mask = (radius >= k * 0.2) & (radius < (k + 1) * 0.2)
                    if mask.any():
                        profiles.append(
                            {
                                "method": method,
                                "target": j,
                                "radius": radius[mask].mean(),
                                "map": y[mask].mean(),
                                "forecast": (a @ ideal)[mask].mean(),
                                "reconstructed": (a @ p)[mask].mean(),
                            }
                        )
            if method == "characteristic":
                amp, _, _, ofs = cal[0]
                print(
                    "Independent characteristic line-cut maximum contrasts:",
                    ((d["c_contrast"] - ofs) / amp).max(axis=0),
                )
    write(out / "populations.csv", rows)
    write(out / "sensitivity.csv", sensitivity)
    write(out / "vacuum_calibration.csv", calibration)
    write(out / "radial_profiles.csv", profiles)
    write(out / "pulse_predictions.csv", forecasts)
    write(out / "overlaps.csv", overlaps)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--out", type=Path, default=HERE / "results")
    run(parser.parse_args().out)
