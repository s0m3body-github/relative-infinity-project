"""Reproduce the GW170817 two-quadrature record from the archived cleaned strains."""

import argparse
import hashlib
import json
from math import pi, radians
from pathlib import Path
from urllib.request import urlretrieve

import h5py
import lal
import lalsimulation
import numpy as np
from scipy import optimize, signal, stats

from .network import (
    HERE,
    SITES,
    antenna,
    arm_terms,
    components,
    donor_weights,
    sky_basis,
)

ROOT = "https://dcc.ligo.org/public/0146/P1700349/001/"
MD5 = (
    "6d2559509a295876e7fae0625ba9862f",
    "6fe9979f3d1c64a180db9860d07f1efb",
    "3f0b3030f2f636a97f3323dc6f500c75",
)
START = 1187007040
EVENT = 1187008868
TC = 14.43  # relative to the 16 s event window
FS = 4096
DURATION = 16
DF = 1 / DURATION
RA = radians(15 * (13 + 9 / 60 + 48.085 / 3600))
DEC = -radians(23 + 22 / 60 + 53.343 / 3600)


def load_strain(directory, download):
    streams = []
    for site, check in zip(SITES, MD5):
        path = directory / f"{site[0]}-{site}_LOSC_CLN_4_V1-{START}-2048.hdf5"
        if download and not path.exists():
            directory.mkdir(parents=True, exist_ok=True)
            tmp = path.with_suffix(".partial")
            urlretrieve(ROOT + path.name, tmp)
            if hashlib.md5(tmp.read_bytes()).hexdigest() != check:
                raise ValueError(f"Checksum mismatch for {tmp.name}")
            tmp.replace(path)
        if hashlib.md5(path.read_bytes()).hexdigest() != check:
            raise ValueError(f"Checksum mismatch for {path.name}")
        with h5py.File(path) as f:
            series = f["strain/Strain"]
            if (
                int(f["meta/GPSstart"][()]) != START
                or series.attrs["Xspacing"] != 1 / FS
            ):
                raise ValueError(f"Time base mismatch at {site}")
            indices = np.r_[64:1664, EVENT - START : EVENT - START + DURATION]
            quality = f["quality/simple/DQmask"][:][indices]
            injection = f["quality/injections/Injmask"][:][indices]
            if not np.all((quality & 15) == 15) or not np.all(injection & 1):
                raise ValueError(f"CBC data quality or injection flag at {site}")
            streams.append(series[:])
    return streams


def window(series, gps, seconds):
    j = (gps - START) * FS
    out = series[j : j + seconds * FS]
    if len(out) != seconds * FS or not np.isfinite(out).all():
        raise ValueError(f"Missing strain at GPS {gps}")
    return out


def orbital_template(mchirp):
    mass = mchirp * 2**0.2 * lal.MSUN_SI
    q = lalsimulation.SimInspiralTaylorF2(
        0.0,
        DF,
        mass,
        mass,
        0.0,
        0.0,
        60.0,
        230.0,
        0.0,
        40e6 * lal.PC_SI,
        lal.CreateDict(),
    )
    return q.data.data.copy()


def fit_donor(data, f, psd, delay):
    """Choose one filter on L1. Coarse grid fixes the basin before local refinement."""
    sel = (f >= 65) & (f <= 85)
    freq = f[sel]
    times = np.arange(TC - 0.08, TC + 0.0801, 0.001)
    phase = np.exp(2j * pi * np.outer(times, freq))
    observed = data[sel] * np.exp(2j * pi * freq * delay) / psd[sel]

    def product(mc):
        q = orbital_template(mc)[sel]
        return observed * np.conj(q) / np.sqrt(np.sum(abs(q) ** 2 / psd[sel]))

    best = (-1, None, None)
    for m in np.linspace(1.18, 1.22, 201):
        strength = abs(phase @ product(m))
        j = int(np.argmax(strength))
        if strength[j] > best[0]:
            best = (strength[j], m, times[j])

    def overlap(pars):
        m, t = pars
        return np.sum(product(m) * np.exp(2j * pi * freq * t))

    # Offsets keep finite-difference and search scales comparable.
    def point(dx):
        return best[1] + dx[0] * 0.0002, best[2] + dx[1] * 0.001

    def objective(dx):
        m, t = point(dx)
        if not (1.18 <= m <= 1.22 and TC - 0.08 <= t <= TC + 0.08):
            return 100
        return -abs(overlap((m, t))) / best[0]

    fit = optimize.minimize(
        objective,
        [0.0, 0.0],
        method="Nelder-Mead",
        options={
            "initial_simplex": [[0.0, 0.0], [0.3, 0.0], [0.0, 0.3]],
            "xatol": 1e-7,
            "fatol": 1e-13,
        },
    )
    if not fit.success:
        raise ArithmeticError(fit.message)
    m, t = point(fit.x)
    return float(m), float(t), float(np.angle(overlap((m, t))))


def finite_arm(station, sky, frequencies):
    factors = []
    for arm_name, length in zip(("x_arm", "y_arm"), station["arm_length_m"]):
        arm = station[arm_name]
        mu = -np.dot(sky[0], arm)
        arg = pi * frequencies * length / lal.C_SI
        travel = (
            np.exp(-1j * arg * (3 + mu)) * np.sinc(arg * (1 - mu) / pi)
            + np.exp(-1j * arg * (1 + mu)) * np.sinc(arg * (1 + mu) / pi)
        ) / 2
        factors.append(np.array(arm_terms(arm, sky)[:2])[:, None] * travel)
    return (factors[0] - factors[1]) / 2


def split_scores(products, freq):
    """Three disjoint subbands in the original broad-band units."""
    masks = (freq < 120, (freq >= 120) & (freq < 160), freq >= 160)
    return np.array([np.sum(products[:, mask], axis=1) for mask in masks])


def split_test(scores, background, weights):
    mix = np.array([1.0, -weights[0], -weights[1]])
    raw = scores @ mix
    controls = background @ mix
    n = len(controls)
    samples = np.concatenate((controls.real, controls.imag), axis=1)
    centered = raw - controls.mean(axis=0)
    residual = np.r_[centered.real, centered.imag]
    cov = np.cov(samples.T) * (1 + 1 / n)
    dim = len(residual)
    threshold = dim * (n - 1) / (n - dim) * stats.f.ppf(0.95, dim, n - dim)
    calibrated = cov.copy()
    for site, coeff, gain, phase in zip(range(3), mix, (0.07, 0.07, 0.10), (3, 3, 10)):
        for perturbation in (gain, 1j * radians(phase)):
            dz = coeff * perturbation * scores[:, site]
            shift = np.r_[dz.real, dz.imag]
            calibrated += np.outer(shift, shift)
    distance = float(residual @ np.linalg.solve(cov, residual))
    larger = 0
    for i, window_score in enumerate(samples):
        others = np.delete(samples, i, axis=0)
        delta = window_score - others.mean(axis=0)
        other_cov = np.cov(others.T) * (1 + 1 / len(others))
        larger += int(delta @ np.linalg.solve(other_cov, delta) >= distance)
    return {
        "observed_minus_forecast_by_band": [components(z) for z in centered],
        "covariance_I_then_Q": cov.tolist(),
        "squared_distance_with_calibration": float(
            residual @ np.linalg.solve(calibrated, residual)
        ),
        "squared_distance": distance,
        "background_scores_at_least_as_large": larger,
        "threshold": float(threshold),
    }


def reduce(directory, download=False):
    strain = load_strain(directory, download)
    stations = json.loads((HERE / "data/stations.json").read_text())
    epoch = lal.LIGOTimeGPS(EVENT + 14) + 0.43
    gmst = float(lal.GreenwichMeanSiderealTime(epoch)) % (2 * pi)
    sky = sky_basis(RA, DEC, gmst)
    conventional = {det.frDetector.prefix: det for det in lal.CachedDetectors}
    for key, station in stations.items():
        det = conventional[key]
        station["lal_tensor"] = list(
            lal.ComputeDetAMResponse(det.response, RA, DEC, 0.0, gmst)
        )
        station["delay_s"] = float(-np.dot(station["location"], sky[0]) / lal.C_SI)
        if (
            abs(
                station["delay_s"]
                - lal.TimeDelayFromEarthCenter(det.location, RA, DEC, epoch)
            )
            > 1.0e-10
        ):
            raise ArithmeticError("Arrival direction convention differs from LAL")

    f = np.arange(int(230 / DF) + 1) * DF
    taper = signal.windows.tukey(DURATION * FS, alpha=2 / DURATION)

    def spectrum(series, gps):
        return np.fft.rfft(window(series, gps, DURATION) * taper)[: len(f)] / FS

    def noise(series):
        nf, psd = signal.welch(
            window(series, START + 64, 512),
            FS,
            nperseg=4 * FS,
            noverlap=2 * FS,
            average="median",
        )
        return np.interp(f, nf, psd)

    psds = [noise(y) for y in strain]
    delays = [stations[s]["delay_s"] for s in SITES]
    m, t, phi = fit_donor(spectrum(strain[1], EVENT), f, psds[1], delays[1])
    sel = (f >= 90) & (f <= 230)
    freq = f[sel]
    q = orbital_template(m)[sel]
    a, b = donor_weights([antenna(stations[s], sky)[:2] for s in SITES])
    common = (psds[0] + a * a * psds[1] + b * b * psds[2])[sel]
    base = np.conj(q) * np.exp(2j * pi * freq * t - 1j * phi) / common
    taps = [base * np.exp(2j * pi * freq * d) for d in delays]

    def spectral_products(gps):
        return [spectrum(y, gps)[sel] * tap for y, tap in zip(strain, taps)]

    controls = []
    subbands = []
    for gps in range(START + 576, 1187008704 - DURATION + 1, DURATION):
        contributions = np.asarray(spectral_products(gps))
        controls.append((gps, np.sum(contributions, axis=1)))
        subbands.append(split_scores(contributions, freq))
    # One component's pooled noise scale. All three instruments use the same units.
    donors = np.array([v[1] for _, v in controls])
    scale = np.sqrt((donors.real.var(ddof=1) + donors.imag.var(ddof=1)) / 2)
    product = np.asarray(spectral_products(EVENT)) / scale
    event = np.sum(product, axis=1)
    event_bands = split_scores(product, freq)
    backgrounds = np.array(subbands) / scale
    breathing = antenna(stations["H1"], sky)[2] / antenna(stations["L1"], sky)[2]
    band_checks = {
        model: split_test(event_bands, backgrounds, weights)
        for model, weights in (
            ("tensor", (a, b)),
            ("zero", (0, 0)),
            ("breathing_from_L1", (breathing, 0)),
        )
    }
    ft = [finite_arm(stations[s], sky, freq) for s in SITES]
    determinant = ft[1][0] * ft[2][1] - ft[1][1] * ft[2][0]
    af = (ft[0][0] * ft[2][1] - ft[0][1] * ft[2][0]) / determinant
    bf = (ft[1][0] * ft[0][1] - ft[1][1] * ft[0][0]) / determinant
    finite_shift = np.sum((af - a) * product[1] + (bf - b) * product[2])
    earlier_sky = sky_basis(RA, DEC, lal.GreenwichMeanSiderealTime(epoch - 4))
    alt = donor_weights([antenna(stations[s], earlier_sky)[:2] for s in SITES])
    earlier_delay = [
        -np.dot(stations[s]["location"], earlier_sky[0]) / lal.C_SI for s in SITES
    ]
    shifted = [
        np.sum(v * np.exp(2j * pi * freq * (d - d0)))
        for v, d, d0 in zip(product, earlier_delay, delays)
    ]
    rotation_shift = (
        alt[0] * shifted[1]
        + alt[1] * shifted[2]
        - shifted[0]
        - (a * event[1] + b * event[2] - event[0])
    )

    def record(gps, total, bands):
        return {
            "gps": gps,
            "scores": [components(z) for z in total],
            "bands": [[components(z) for z in band] for band in bands],
        }

    return {
        "ra": RA,
        "dec": DEC,
        "gmst": gmst,
        "stations": stations,
        "md5": dict(zip(SITES, MD5)),
        "filter": {
            "site": "L1",
            "fit_Hz": [65, 85],
            "score_Hz": [90, 230],
            "chirp_mass_solar": m,
            "tc_offset_s": t,
            "phase_rad": phi,
            "common_scale": float(scale),
            "noise_start": START + 64,
            "noise_duration": 512,
        },
        "event": record(EVENT, event, event_bands),
        "controls": [
            record(g, row / scale, bands)
            for (g, row), bands in zip(controls, backgrounds)
        ],
        "subbands": band_checks,
        "sensitivities": {
            "single_round_trip_forecast_shift": components(finite_shift),
            "earth_rotation_earlier_4s_residual_shift": components(rotation_shift),
        },
    }


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--inputs", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--download", action="store_true")
    args = p.parse_args()
    args.out.parent.mkdir(parents=True, exist_ok=True)
    result = reduce(args.inputs, args.download)
    args.out.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
    print(
        json.dumps(
            {k: result[k] for k in ("filter", "event", "sensitivities")}, indent=2
        )
    )
