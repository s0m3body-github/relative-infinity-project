"""Reproduce the full four-port Stokes spectra from the public digitizer quadratures."""

import argparse
import csv
import gzip
import io
import json
from pathlib import Path

import numpy as np
from scipy.interpolate import RegularGridInterpolator
from scipy.optimize import least_squares

from . import data
from .floquet import stokes


def _single_qubits(z):
    folder = "all_data/Fig 1/"

    def voltage(name):
        power, f, *vals = data.sections(z, name)
        n = len(power)
        return power, np.array(f), np.array(vals[:n]) - 1j * np.array(vals[n:])

    def residual(params, frequency, observed):
        centre, width, gain = params
        return abs(1 - gain / (width - 1j * (frequency - centre))) ** 2 - observed

    _, _, base = voltage(
        next(n for n in z.namelist() if n.startswith(folder + "vna_trans_base"))
    )
    fits = []
    for label in ("Q1", "Q2"):
        power, f, signal = voltage(
            next(n for n in z.namelist() if n.startswith(folder + label + "_"))
        )
        for i, db in enumerate(power[:4]):
            actual = abs(signal[i] / base[0]) ** 2
            x = (f - 6.129) * 1000

            fit = least_squares(
                residual,
                (0, 4, 2.2),
                args=(x, actual),
                bounds=([-10, 0.2, 0], [10, 15, 8]),
            )
            centre, width, gain = fit.x
            fits.append(
                {
                    "qubit": label,
                    "source_dBm": db,
                    "centre_GHz": 6.129 + centre / 1000,
                    "half_radiative_MHz": gain,
                    "coherence_MHz": width,
                    "power_rms": float(np.mean(fit.fun**2) ** 0.5),
                }
            )
    return fits


def _model(angles, freq, **kwargs):
    phase = np.exp(1j * np.deg2rad(angles[:, None]))
    pair = {}
    for reverse in (False, True):
        reflection, transmission = stokes(
            0, freq[None, :], reverse, phase_factor=phase, **kwargs
        )
        pair["S11" if reverse else "S22"] = reflection
        pair["S21" if reverse else "S12"] = transmission
    return np.array([pair[p] for p in data.PORTS])


def _per_port_scale(y, x):
    """Determine a multiplicative gain and nonnegative power pedestal on controls."""
    xs = x.reshape(4, -1)
    ys = y.reshape(4, -1)
    scale = []
    base = []
    for model, obs in zip(xs, ys, strict=True):
        slope, offset = np.linalg.lstsq(
            np.c_[model, np.ones(len(model))], obs, rcond=None
        )[0]
        if offset < 0:
            slope = model @ obs / (model @ model)
            offset = 0.0
        scale.append(slope)
        base.append(offset)
    return np.array(scale)[:, None, None], np.array(base)[:, None, None]


def reproduce(archive, out):
    out.mkdir(parents=True, exist_ok=True)
    raw = []
    ref = []
    with data.open_archive(archive) as z:
        singles = _single_qubits(z)
        for port in data.PORTS:
            angles, f, ii, qq = data.measured(z, port)
            hardware = np.array(angles, dtype=int)
            alpha = hardware - 180
            i0 = np.argmin(abs(np.array(f) - 6.125))
            detuning = (np.array(f) - f[i0]) * 1000
            phase_grid, freq_grid, matrix = data.theory(
                z, "R" if port[1] == port[2] else "T"
            )
            valid = (detuning >= freq_grid[0] - 1e-8) & (
                detuning <= freq_grid[-1] + 1e-8
            )
            omega = detuning[valid]
            angle_ref = np.clip(
                np.deg2rad(-alpha if port in ("S11", "S21") else alpha),
                phase_grid[0],
                phase_grid[-1],
            )
            grid = np.meshgrid(
                np.clip(omega, freq_grid[0], freq_grid[-1]), angle_ref, indexing="xy"
            )
            ref.append(
                RegularGridInterpolator((freq_grid, phase_grid), matrix)(
                    np.stack(grid, axis=-1)
                )
            )
            raw.append((np.array(ii) ** 2 + np.array(qq) ** 2)[:, valid])
        shifts = np.loadtxt(
            z.open("all_data/Fig 4/theory/221111_shifts.txt"), delimiter=","
        )[[19, 18]]
        grid_prediction = _model(
            np.rad2deg(phase_grid), np.array(freq_grid), centres=shifts, order=6
        )
        grid_difference = max(
            float(np.max(abs(grid_prediction[i] - np.array(data.theory(z, key)[2]).T)))
            for i, key in ((3, "R"), (1, "T"))
        )
    powers, reference = np.array(raw), np.array(ref)
    ctrl = np.isin(hardware, data.CONTROLS)
    test = ~ctrl & (hardware != 360)
    c0 = np.argmin(abs(omega))
    y = powers / powers[:, ctrl, c0].mean(axis=1)[:, None, None]

    def normalized(model):
        return model / model[:, ctrl, c0].mean(axis=1)[:, None, None]

    nominal = normalized(_model(alpha, omega))
    independent = normalized(_model(alpha, omega, mutual=False))
    reference = normalized(reference)
    # Refit registration to four control angles only. Widths come from different single-qubit data.
    weak = [s for s in singles if s["source_dBm"] == -60]
    widths = {
        "radiative": tuple(v["half_radiative_MHz"] for v in weak),
        "coherence": tuple(v["coherence_MHz"] for v in weak),
    }

    def controls(par):
        values = _model(alpha[ctrl] + par[2], omega, centres=par[:2], **widths)
        scale, offset = _per_port_scale(y[:, ctrl], values)
        return (values * scale + offset - y[:, ctrl]).ravel()

    fit = least_squares(
        controls, [0, 0, 0], bounds=([-6, -6, -45], [6, 6, 45]), xtol=1e-10
    )
    if not fit.success:
        raise ArithmeticError(fit.message)
    fitted = _model(alpha + fit.x[2], omega, centres=fit.x[:2], **widths)
    scale, offset = _per_port_scale(y[:, ctrl], fitted[:, ctrl])
    fitted = fitted * scale + offset
    constant = np.broadcast_to(y[:, ctrl].mean(axis=1)[:, None, :], y.shape)

    def rms(a):
        return float(np.mean(a * a) ** 0.5)

    models = {
        "independent": independent,
        "resolved": nominal,
        "published": reference,
        "registered": fitted,
        "phase_blind": constant,
    }
    notes = {
        "frequency_GHz_at_zero": f[i0],
        "num_frequencies": len(omega),
        "num_test": int(4 * test.sum() * len(omega)),
        "single_qubit_fits": singles,
        "calibration_angles_hardware_deg": list(data.CONTROLS),
        "registered_centres_MHz": fit.x[:2].tolist(),
        "phase_offset_deg": fit.x[2],
        "registered_gains": scale.ravel().tolist(),
        "registered_pedestals": offset.ravel().tolist(),
        "authors_archived_centre_shifts_MHz": shifts.tolist(),
        "max_difference_from_native_unscaled_reference_grid": grid_difference,
        "repeat_difference_rms_div_sqrt2": {
            p: rms((y[i, -1] - y[i, 0]) / np.sqrt(2)) for i, p in enumerate(data.PORTS)
        },
        "num_measured_frequency_bins": len(f),
        "min_detuning_MHz": omega.min(),
        "max_detuning_MHz": omega.max(),
        "order_8_vs_12_max_power_change": float(
            np.max(abs(nominal - normalized(_model(alpha, omega, order=12))))
        ),
        "scores": {},
    }
    for name, pred in models.items():
        err = (pred - y)[:, test]
        notes["scores"][name] = {
            "rms": rms(err),
            "mean_signed": float(err.mean()),
            "per_port_rms": {p: rms(err[i]) for i, p in enumerate(data.PORTS)},
        }
    notes["frequency_slice_checks"] = []
    for label, offset in (
        ("notebook input", 0.0),
        ("20 MHz below notebook input", -20.0),
        ("20 MHz below nominal 6.129 GHz", (6.109 - f[i0]) * 1000),
    ):
        k = int(np.argmin(abs(omega - offset)))
        notes["frequency_slice_checks"].append(
            {
                "choice": label,
                "frequency_GHz": f[i0] + omega[k] / 1000,
                "registered_detuning_MHz": omega[k],
                "held_out_rms": {
                    name: rms((pred - y)[:, test, k]) for name, pred in models.items()
                },
            }
        )
    for j in (0, -1):
        notes.setdefault("control_edge_checks", []).append(
            {
                "detuning_MHz": float(omega[j]),
                "repeat_mean_abs_difference": float(
                    abs(y[:, 0, j] - y[:, -1, j]).mean()
                ),
            }
        )
    (out / "spectral_scores.json").write_text(json.dumps(notes, indent=2) + "\n")
    with (
        (out / "spectral_residuals.csv.gz").open("wb") as disk,
        gzip.GzipFile(
            filename="", fileobj=disk, mode="wb", mtime=0, compresslevel=6
        ) as packed,
        io.TextIOWrapper(packed, encoding="utf-8", newline="") as fp,
    ):
        w = csv.writer(fp)
        w.writerow(
            [
                "port",
                "alpha_deg",
                "detuning_MHz",
                "measured_normalized_power",
                *[name + "_minus_measured" for name in models],
                "resolved_minus_published",
            ]
        )
        for i, port in enumerate(data.PORTS):
            for j in np.flatnonzero(test):
                for k, det in enumerate(omega):
                    observed = y[i, j, k]
                    w.writerow(
                        [
                            port,
                            alpha[j],
                            f"{det:.3f}",
                            f"{observed:.9g}",
                            *[
                                f"{pred[i, j, k] - observed:.9g}"
                                for pred in models.values()
                            ],
                            f"{nominal[i, j, k] - reference[i, j, k]:.9g}",
                        ]
                    )
    return notes


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("archive", type=Path)
    p.add_argument("--out", type=Path, required=True)
    args = p.parse_args()
    print(reproduce(args.archive, args.out)["scores"])
