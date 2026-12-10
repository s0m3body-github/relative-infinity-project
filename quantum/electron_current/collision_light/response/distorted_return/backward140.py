"""Replay the two-energy fit and the retrospective 140° test from archived detector amplitudes."""
import csv
import gzip
import json
from pathlib import Path

import numpy as np

DATA = Path(__file__).with_name("data") / "backward140"
TARGETS = ("34", "36", "angular", "radial")
COEFFICIENTS = (
    "S_triplet_11", "S_triplet_22", "S_triplet_12",
    "P_singlet_11", "P_singlet_22", "P_singlet_12",
    "P_triplet_11", "P_triplet_22", "P_triplet_12", "D_singlet", "D_triplet",
)


def read_csv(name):
    with (DATA / name).open(newline="") as stream:
        return list(csv.DictReader(stream))


def complex_array(pairs):
    parts = np.asarray(pairs)
    return parts[..., 0] + 1j * parts[..., 1]


def interactions(parameters):
    """Return one symmetric interaction per partial wave and spin, in Hartrees."""
    count = len(parameters)
    s_wave = np.zeros((count, 2, 2, 2))
    p_wave = np.zeros_like(s_wave)
    for matrix, spin, offset in ((s_wave, 1, 0), (p_wave, 0, 3), (p_wave, 1, 6)):
        a, b, c = parameters[:, offset:offset + 3].T
        matrix[:, spin, 0, 0] = a
        matrix[:, spin, 1, 1] = b
        matrix[:, spin, 0, 1] = matrix[:, spin, 1, 0] = c
    return s_wave, p_wave, parameters[:, 9:11, None, None]


def predict(detector, rows, parameters):
    base = complex_array(detector["base"])
    amplitudes = np.broadcast_to(base, (len(parameters), *base.shape)).copy()
    for matrix, sector in zip(interactions(parameters), detector["sectors"], strict=True):
        green = complex_array(sector["green"])
        incident = complex_array(sector["incident"])[..., None]
        basis = complex_array(sector["basis"])
        source = np.linalg.solve(np.eye(green.shape[-1]) + matrix @ green, -(matrix @ incident))
        amplitudes += np.einsum("acsi,nsi->nacs", basis, source[..., 0])

    spin_weights = (0.25, 0.75)
    speed = np.asarray(detector["speed"])
    intensity = (abs(amplitudes) ** 2 @ spin_weights) * speed
    two_s, p_zero, p_one = np.moveaxis(intensity[..., 1:], -1, 0)
    two_p = p_zero + 2 * p_one
    coherence = (amplitudes[:, :, 3] * amplitudes[:, :, 2].conj() @ spin_weights) * speed[:, 3]
    observables = {"two_s": two_s, "two_p": two_p, "excitation": two_s + two_p,
                   "s_over_p": two_s / two_p, "lam": p_zero / two_p, "real": coherence.real / two_p}
    return np.column_stack([observables[r["channel"]][:, detector["angles"].index(int(r["angle_deg"]))]
                            for r in rows])


def main():
    with gzip.open(DATA / "detectors.json.gz", "rt") as stream:
        detectors = json.load(stream)
    measurements = read_csv("measurements.csv")
    candidates = read_csv("coefficients.csv")
    fitted, = [i for i, c in enumerate(candidates) if c["selection"] == "fit"]
    held = np.array([c["selection"] == "withheld" for c in candidates])
    speed_scaled = np.array([c["law"] == "speed" for c in candidates])
    strengths = np.array([[float(c[key]) for key in COEFFICIENTS] for c in candidates])
    worst = np.zeros(len(candidates))
    backward = {}

    for energy in (54.4, 50):
        rows = [r for r in measurements if float(r["energy_eV"]) == energy]
        observed = np.array([float(r["measured"]) for r in rows])
        bars = np.array([int(r["allowed_bars"]) for r in rows])
        lower = (observed - [float(r["lower_bar"]) for r in rows]) * bars
        upper = ([float(r["upper_bar"]) for r in rows] - observed) * bars
        selected = np.array([r["in_fit"] == "1" for r in rows])
        training = selected & [energy != 54.4 or r["angle_deg"] != "140" for r in rows]
        parameters = strengths * np.where(speed_scaled, np.sqrt(energy / 54.4), 1.0)[:, None]
        models = (*TARGETS, "12") if energy == 54.4 else TARGETS
        for model in models:
            values = predict(detectors[f"{model}-{energy:g}"], rows, parameters)
            column = "control_12" if model == "12" else "fit_" + model
            np.testing.assert_allclose(values[fitted], [float(r[column]) for r in rows], rtol=2e-8, atol=1e-10)
            signed = (values - observed) / np.where(values >= observed, upper, lower)
            if model in TARGETS:
                worst[fitted] = max(worst[fitted], np.max(abs(signed[fitted, selected])))
                worst[held] = np.maximum(worst[held], np.max(abs(signed[held][:, training]), axis=1))
            if energy == 54.4:
                idx, = [i for i,r in enumerate(rows) if r["angle_deg"] == "140" and r["channel"] == "s_over_p"]
                backward[model] = values[:, idx]
            count = np.count_nonzero(abs(signed[fitted, selected]) <= 1)
            print(f"{model:>7}  {energy:4g} eV   {count}/{selected.sum()} selected entries")

    archived = np.array([float(c["max_training_width"]) for c in candidates])
    np.testing.assert_allclose(worst, archived, rtol=1e-7, atol=1e-7)
    np.testing.assert_array_equal(worst <= 1, archived <= 1)
    included = worst <= 1
    qualifying = included & held
    for model in TARGETS:
        expected = [float(c["ratio_" + model]) for c, keep in zip(candidates, included) if keep]
        np.testing.assert_allclose(backward[model][included], expected, rtol=1e-8)
    predictions = np.stack([backward[m][qualifying] for m in TARGETS])
    print(f"Fitted maximum residual in allowed widths   {worst[fitted]:.6f}")
    print(f"Qualifying withheld-angle candidates       {qualifying.sum()}/{held.sum()}")
    print(f"Their 140° 2s/2p ratios                    {predictions.min():.6f} to {predictions.max():.6f}")
    print(f"Unfitted 12-orbital control, 140° 2s/2p     {backward['12'][fitted]:.6f}")


if __name__ == "__main__":
    main()
