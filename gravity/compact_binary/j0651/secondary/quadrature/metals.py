"""Held-night trials of two laboratory magnesium groups on the original Keck ESI pixels."""

import argparse
import csv
import json
from pathlib import Path

import numpy as np
from scipy.special import erf

from .. import spectra
from ..orbit import C_KMS
from .diagnostics import gaussian_bin

LINES = {
    "MgII": ([4481.126, 4481.325], [0.57, 0.43], 4481.2, 45.0),
    "MgI": ([5167.322, 5172.684, 5183.604], [1 / 9, 3 / 9, 5 / 9], 5176.0, 52.0),
    "Hbeta": ([4861.333], [1.0], 4861.333, 78.0),
}
RIVALS = (318.43147, 346.33479)
KS = np.unique(np.r_[np.arange(100.0, 701.0, 5), 305.0, 331.1, *RIVALS])
F = 0.037


def project(basis, values):
    return values - (basis @ (np.swapaxes(basis, 1, 2) @ values[:, :, None]))[:, :, 0]


class Pixels:
    def __init__(self, data, meta, mask, line, intrinsic, degree, aperture):
        lines, self.strengths, self.centre, span = LINES[line]
        self.lines = np.array(lines)
        wave = data["wave"][mask]
        use = np.any(abs(wave - self.centre) < span, axis=0)
        self.wave = wave[:, use]
        counts = data["wide" if aperture == "wide" else "flux"][mask][:, use]
        variance = data["wide_variance" if aperture == "wide" else "variance"][mask][
            :, use
        ]
        pos = (self.wave - self.centre) / span
        self.weight = (abs(pos) < 1) / np.sqrt(variance)
        # Use the continuum wings to calibrate the stellar counts in each exposure.
        design = np.stack([pos**i for i in range(degree + 1)], axis=2)
        wing = abs(pos) > 0.50
        coeff = spectra.fit_linear(design, counts, self.weight**2 * wing)
        cont = (design @ coeff[:, :, None])[:, :, 0]
        self.cont = cont
        rough = counts - cont
        self.weight *= abs(rough * self.weight) < 7.0
        self.q = np.linalg.qr(design * self.weight[:, :, None], mode="reduced")[0]
        self.obs = project(self.q, self.weight * counts)
        dif = np.diff(self.wave, axis=1)
        mid = (self.wave[:, 1:] + self.wave[:, :-1]) / 2
        self.low = np.c_[self.wave[:, 0] - dif[:, 0] / 2, mid]
        self.high = np.c_[mid, self.wave[:, -1] + dif[:, -1] / 2]
        inst = np.array(
            [float(m["median_arc_sigma_pix"]) for m, b in zip(meta, mask) if b]
        ) * np.median(dif, axis=1)
        self.sigma = np.hypot(inst, intrinsic * self.centre / C_KMS)[:, None]
        self.intrinsic = intrinsic
        bjd = np.array([float(m["mid_bjd_tdb"]) for m, b in zip(meta, mask) if b])
        angle = 2 * np.pi * spectra.phase(bjd)
        self.sine = np.sin(angle)
        nodes, self.shutter_weights = np.polynomial.legendre.leggauss(3)
        self.shutter_weights /= 2
        self.shutter_sines = np.sin(
            angle[None, :] + nodes[:, None] * np.pi * 15 / spectra.P
        )
        self.orbit = np.floor((bjd - spectra.T0) * 86400 / spectra.P).astype(int)

    def signal(self, k, gamma):
        shape = np.zeros_like(self.wave)
        for sine, weight in zip(self.shutter_sines, self.shutter_weights):
            u = (gamma + k * sine)[:, None] / C_KMS
            for lam, relative_strength in zip(self.lines, self.strengths):
                shape += (
                    weight
                    * relative_strength
                    * gaussian_bin(
                        self.low,
                        self.high,
                        lam * (1 + u),
                        self.sigma,
                        error_function=erf,
                    )
                )
        return project(self.q, -self.weight * self.cont * shape)

    def black_equivalent_width(self):
        # Maximum secondary-rest equivalent width for a nonnegative Gaussian absorption profile.
        wave = np.linspace(min(self.lines) - 12, max(self.lines) + 12, 4001)
        sig = self.centre * self.intrinsic / C_KMS
        density = sum(
            w * np.exp(-0.5 * ((wave - lam) / sig) ** 2) / (np.sqrt(2 * np.pi) * sig)
            for w, lam in zip(self.strengths, self.lines)
        )
        return F / max(density)


def scan(pixels, line):
    bright = line == "Hbeta"
    nuisance = np.stack(
        [
            pixels.signal(0.0, 0.0),
            pixels.signal(331.1, 12.3) if bright else pixels.signal(-616.9, -7.7),
        ],
        axis=-1,
    )
    Q = np.linalg.qr(nuisance.reshape(-1, 2), mode="reduced")[0]

    def remove(z):
        vec = z.ravel()
        return (vec - Q @ (Q.T @ vec)).reshape(z.shape)

    residual = remove(pixels.obs)
    templates = np.array(
        [
            remove(pixels.signal(-k if bright else k, -7.7 if bright else 12.3))
            for k in KS
        ]
    )
    dot = np.einsum("kep,ep->ke", templates, residual)
    norm = np.einsum("kep,kep->ke", templates, templates)
    D, B = dot.sum(axis=1), norm.sum(axis=1)
    a = np.maximum(D / B, 0)
    gain = 2 * a * D - a * a * B
    i = np.argmax(gain)
    indices = [np.flatnonzero(KS == v)[0] for v in RIVALS]
    best_k = float(KS[i])
    cycle_scores = []
    for j in indices:
        amp = D[j] / B[j]
        scores = dot[j] - amp * norm[j]
        blocks = np.array(
            [scores[pixels.orbit == o].sum() for o in np.unique(pixels.orbit)]
        )
        cycle_scores.append(
            dict(
                equivalent_width_A=float(amp),
                cluster_sd_A=float(
                    np.linalg.norm(blocks)
                    / B[j]
                    * np.sqrt(len(blocks) / (len(blocks) - 1))
                ),
            )
        )
    groups = np.unique(pixels.orbit)
    nuisance_ew = np.linalg.lstsq(
        nuisance.reshape(-1, 2), pixels.obs.ravel(), rcond=None
    )[0]
    result = dict(
        exposures=len(pixels.sine),
        cycles=len(groups),
        best_kms=best_k,
        best_equivalent_width_A=float(a[i]),
        best_chi2_gain=float(gain[i]),
        null_nuisance_EW_A=nuisance_ew.tolist(),
        rival_signed_EW=cycle_scores,
        best_index=int(i),
    )
    if bright:
        return result, D, B
    s = float(pixels.black_equivalent_width())
    j, l = indices
    cross = np.einsum("kep,ep->k", templates, templates[l])
    pure = s * s * (B - 2 * cross)
    plus = D + s * cross
    injected_k = float(KS[np.argmax(np.maximum(plus, 0) ** 2 / B)])
    # Keep a null residual with the fitted secondary removed as a second injection preparation.
    clean = D - a[i] * np.einsum("kep,ep->k", templates, templates[i])
    clean_k = float(KS[np.argmax(np.maximum(clean + s * cross, 0) ** 2 / B)])
    fixed_contrast = s * s * (norm[l] - norm[j]) - 2 * s * (dot[l] - dot[j])
    difblock = [fixed_contrast[pixels.orbit == o].sum() for o in groups]
    result.update(
        max_adopted_EW_A=s,
        unit_EW_rival_distance_per_A=float(np.linalg.norm(templates[j] - templates[l])),
        max_line_rival_distance=float(s * np.linalg.norm(templates[j] - templates[l])),
        rival_delta_chi2=float(fixed_contrast.sum()),
        rival_orbit_scatter=float(np.std(difblock, ddof=1) * np.sqrt(len(groups))),
        injection_kms=dict(
            noiseless=float(KS[np.argmin(pure)]),
            actual_residual=injected_k,
            cleaned_residual=clean_k,
        ),
    )
    return result, D, B


def evaluate(
    data_path, mode, cut=0.80, degree=1, intrinsic=25, aperture="default", prefix="esi"
):
    data = np.load(data_path / (prefix + ".npz"))
    meta = list(csv.DictReader((data_path / (prefix + "-exposures.csv")).open()))
    bjd = np.array([float(r["mid_bjd_tdb"]) for r in meta])
    sine = np.sin(2 * np.pi * spectra.phase(bjd))
    nights = np.array([r["koaid"][3:11] for r in meta])
    results = {}
    curves = {}
    for line in ("MgII", "MgI", "Hbeta"):
        each = {}
        samples = []
        for n in np.unique(nights):
            mask = (nights == n) & (abs(sine) >= cut)
            pixel = Pixels(
                data,
                meta,
                mask,
                line,
                600 if line == "Hbeta" else intrinsic,
                degree,
                aperture,
            )
            row, D, B = scan(pixel, line)
            each[n] = row
            samples.append((n, D, B))
            g = np.maximum(D, 0) ** 2 / B
            curves[f"{mode}/{line}/{n}"] = np.c_[KS, D / B, 1 / np.sqrt(B), g].tolist()
        folds = []
        if len(samples) == 2:
            for train, test in ((0, 1), (1, 0)):
                n, _, _ = samples[train]
                m, D, B = samples[test]
                i = each[n]["best_index"]
                a = each[n]["best_equivalent_width_A"]
                folds.append(
                    dict(
                        train=n,
                        test=m,
                        frozen_kms=float(KS[i]),
                        frozen_EW_A=a,
                        test_chi2_minus_null=float(a * a * B[i] - 2 * a * D[i]),
                    )
                )
        results[line] = dict(nights=each, held_nights=folds)
    return results, curves


def hydrogen_control(keck, gridpath):
    from ....strong_fall.moving_shell.stress.spectra import atmosphere

    data = np.load(keck / "esi.npz")
    meta = list(csv.DictReader((keck / "esi-exposures.csv").open()))
    bjd = np.array([float(m["mid_bjd_tdb"]) for m in meta])
    ph = 2 * np.pi * spectra.phase(bjd)
    keep = abs(np.sin(ph)) >= 0.80
    sinp, cosp = np.sin(ph[keep]), np.cos(ph[keep])
    group = np.floor((bjd[keep] - spectra.T0) * 86400 / spectra.P).astype(int)
    day = np.array([m["koaid"][3:11] for m, b in zip(meta, keep) if b])
    w, t, g, models = atmosphere.load(gridpath)
    interp = atmosphere.interpolate(t, g, models)
    grid = (w, interp([[16530, 6.76]])[0], interp([[8700, 7.83]])[0])
    lines = [
        spectra.Line(data, grid, keep, c, width, "default")
        for c, width in spectra.LINES
    ]
    for line in lines:
        line.condition(np.zeros(len(day)))
    dates = np.unique(day)
    results = {}
    for n in dates:
        mask = day == n
        best = spectra.primary_fit(
            lines, sinp, cosp, mask, group, fixed=[0.0, 0.0, 0.0]
        )
        v = best["gamma"] - best["sine"] * sinp + best["cosine"] * cosp
        change = 0.0
        for line in lines:
            moved = line.residual(v)[0]
            stationary = line.residual(np.full(len(day), best["gamma"]))[0]
            change += np.sum(((moved**2 - stationary**2) * line.weight)[~mask])
        results[n] = dict(fit=best, test_chi2_minus_stationary=float(change))
    return results


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--keck", type=Path, required=True)
    p.add_argument("--grid", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True)
    a = p.parse_args()
    runs = {}
    curves = {}
    for name, args in [
        ("nominal", {}),
        ("wide", {"aperture": "wide"}),
        ("curved", {"degree": 2}),
        ("broad", {"intrinsic": 100}),
        ("closer_quadrature", {"cut": 0.92}),
        ("lower_aperture", {"prefix": "comparison"}),
    ]:
        runs[name], c = evaluate(a.keck, name, **args)
        if name == "nominal":
            curves = c
    (a.out / "magnesium.json").write_text(
        json.dumps(
            dict(
                rival_kms=RIVALS,
                secondary_light=F,
                bright_hydrogen=hydrogen_control(a.keck, a.grid),
                runs=runs,
            ),
            indent=2,
        )
        + "\n"
    )
    with (a.out / "magnesium-profiles.csv").open("w", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(
            ["case", "kms", "signed_EW_A", "pixel_sd_A", "positive_chi2_gain"]
        )
        for key, rows in curves.items():
            writer.writerows([[key, *x] for x in rows])
