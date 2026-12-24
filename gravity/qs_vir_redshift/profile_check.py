"""Blue-arm flux fit with a local continuum and an optional moving emission line."""

import numpy as np
from scipy.optimize import least_squares


def blue_flux_fits(data, meta, covariance_records, mg_rest, period, c):
    wave = data["mg"]
    window = (wave > 4474) & (wave < 4489)
    wave = wave[window]
    basis = np.stack([np.ones_like(wave), wave - wave.mean()])
    projection = np.linalg.qr(basis.T)[0]

    def detrend(spectra):
        return spectra - (spectra @ projection) @ projection.T

    def residual(p, observed, X, illumination, red_delta, y, weight):
        blue_delta = observed - (X @ p[:3])[:, None]
        model = -p[3] * np.exp(-0.5 * (blue_delta / p[4]) ** 2)
        if len(p) == 7:
            model += illumination * p[5] * np.exp(-0.5 * (red_delta / p[6]) ** 2)
        return ((y - detrend(model)) * weight).ravel()

    output = []
    flux = data["mg_flux"].astype(float)
    med = np.median(flux, axis=1)
    snr = med / np.maximum(np.median(data["mg_err"], axis=1), 1e-10)
    phi = meta["phase"]
    for year in (2013, 2014):
        keep = (
            (meta["year"] == year)
            & (snr > 3)
            & (np.minimum(phi, 1 - phi) > 0.05)
            & (np.abs(phi - 0.5) > 0.05)
        )
        y = detrend(np.clip(flux[keep][:, window] / med[keep, None], -0.5, 2.5))
        phase = 2 * np.pi * phi[keep]
        sinc = np.sinc(meta["seconds"][keep] / (86400 * period))
        X = np.column_stack(
            [np.ones_like(phase), np.sin(phase) * sinc, np.cos(phase) * sinc]
        )
        observed = c * (
            (wave[None, :] / mg_rest) * (1 + meta["bary"][keep, None] / c) - 1
        )
        weight = np.clip(snr[keep, None], 0, 30)
        orbit = covariance_records[str(year) + "_baseline"]["parameters"]
        red_delta = observed - (X @ orbit[3:])[:, None]
        illumination = (1 - np.cos(phase)[:, None]) / 2
        for emission in (False, True):
            init = list(orbit[:3]) + [0.04, 35]
            low = [-90, -210, -50, 0, 8]
            high = [120, -70, 50, 0.8, 90]
            if emission:
                init += [0.02, 45]
                low += [0, 8]
                high += [0.8, 140]
            result = least_squares(
                residual,
                init,
                args=(observed, X, illumination, red_delta, y, weight),
                bounds=(low, high),
                ftol=1e-8,
            )
            assert result.success
            p = result.x
            output.append(
                {
                    "year": year,
                    "emission": emission,
                    "gamma_mg": p[0],
                    "K_mg": np.hypot(*p[1:3]),
                    "depth": p[3],
                    "width": p[4],
                    "emission_depth": p[5] if emission else 0,
                    "emission_width": p[6] if emission else 0,
                    "delta_sodium": p[0] - orbit[3],
                }
            )
    return output
