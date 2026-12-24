"""Profile the magnetic geometry of the Effelsberg and MeerKAT polarization sweeps."""

import numpy as np
from astropy.io import fits
from scipy.optimize import least_squares

from . import archive

DEG = np.pi / 180


def direction(phase, zeta, alpha, origin, hand=1):
    """Complex unit vector in the Q,U plane. All four angles are in radians."""
    delta = phase - origin
    a = np.sin(zeta) * np.cos(alpha) - np.cos(zeta) * np.sin(alpha) * np.cos(delta)
    b = hand * np.sin(alpha) * np.sin(delta)
    # The direction at an exact pole crossing is undefined.
    return (a + 1j * b) / (a - 1j * b + 1e-30)


def start_grid(zeta, phase_centre):
    # Include near-grazing sweeps as well as solutions on the opposite magnetic pole.
    alphas = np.unique(
        np.clip(
            np.r_[5:180:10, zeta + np.array([-12.0, -5.0, -2.0, 2.0, 5.0, 12.0])],
            0.1,
            179.9,
        )
    )
    origins = np.unique(
        np.r_[np.arange(-180.0, 180.0, 15.0), np.arange(-32.0, 34.0, 2.0)]
    )
    for alpha in alphas:
        for delta in origins:
            yield np.array([alpha, phase_centre + delta])


def starts(scores, n=5):
    selected = []
    for _, x in sorted(scores, key=lambda a: a[0]):
        if all(
            abs(x[0] - y[0]) > 4 or abs((x[1] - y[1] + 180) % 360 - 180) > 7
            for y in selected
        ):
            selected.append(x)
            if len(selected) == n:
                break
    return selected


def effelsberg(data, zeta, fixed_alpha=None):
    phase, pa, sigma = (
        np.loadtxt(data / "effelsberg-pa.csv", delimiter=",", skiprows=1).T * DEG
    )
    signal = np.exp(2j * pa)
    best = None
    for hand in (1, -1):

        def difference(alpha, origin):
            return signal / direction(
                phase, zeta * DEG, alpha * DEG, origin * DEG, hand
            )

        def zero(v):
            return np.angle(np.sum(v / sigma**2)) / 2

        def residual(x):
            alpha, origin, offset = (fixed_alpha, *x) if fixed_alpha is not None else x
            diff = difference(alpha, origin) * np.exp(-2j * offset * DEG)
            return np.angle(diff) / (2 * sigma)

        def approx(x):
            v = difference(*x)
            return np.sum((np.angle(v * np.exp(-2j * zero(v))) / (2 * sigma)) ** 2)

        grid = (
            start_grid(zeta, 194.0)
            if fixed_alpha is None
            else (np.array([fixed_alpha, phi]) for phi in np.arange(10.0, 370.0, 2.0))
        )
        for alpha, origin in starts([(approx(x), x) for x in grid]):
            initial = [origin, zero(difference(alpha, origin)) / DEG]
            if fixed_alpha is None:
                initial.insert(0, alpha)
            lo = [0.01, -900, -900] if fixed_alpha is None else [-900, -900]
            hi = [179.99, 900, 900] if fixed_alpha is None else [900, 900]
            opt = least_squares(
                residual, initial, bounds=(lo, hi), ftol=1e-12, xtol=1e-12
            )
            square = float(opt.fun @ opt.fun)
            a, o, offset = (fixed_alpha, *opt.x) if fixed_alpha is not None else opt.x
            if best is None or square < best["chi2"]:
                best = dict(
                    chi2=square,
                    dof=len(pa) - len(opt.x),
                    alpha_deg=float(a),
                    origin_deg=float(o % 360),
                    pa_zero_deg=float(offset % 180),
                    hand=hand,
                )
    return best


def meerkat_data(data, width=4):
    with fits.open(data / archive.PROFILE) as h:
        sub = h["SUBINT"]
        assert sub.header["POL_TYPE"] == "IQUV"
        hist = h["HISTORY"].data[-1]
        assert hist["DEDISP"] == 0 and hist["RM_CORR"] == 1
        row = sub.data[0]
        freq = row["DAT_FREQ"].copy()
        n = sub.header["NBIN"]
        assert n == 1024 and all(row["DAT_WTS"] > 0)
        quv = row["DATA"].astype(float) * row["DAT_SCL"].reshape(4, -1, 1) + row[
            "DAT_OFFS"
        ].reshape(4, -1, 1)
        pars = dict(
            (r[0].split()[0], r[0].split()[1])
            for r in h["PSRPARAM"].data
            if r[0].strip()
        )
        shift = (
            4148.808 * float(pars["DM"]) * (freq**-2 - 1284**-2) * float(pars["F0"]) * n
        )
    rotations = np.rint(shift).astype(int)
    aligned = np.stack(
        [np.roll(quv[:, j], -k, axis=-1) for j, k in enumerate(rotations)], axis=1
    )
    profiles = aligned.reshape(4, len(freq), -1, width).mean(-1)
    phase = (np.arange(n // width) * width + (width - 1) / 2) / n
    off = (phase > 0.20) & (phase < 0.70)
    profiles -= profiles[:, :, off].mean(-1)[:, :, None]
    white_I = profiles[0] / profiles[0, :, off].std(axis=0, ddof=1)[:, None]
    total = white_I.sum(axis=0)
    # The gate uses Stokes I alone, across all eight frequencies.
    on = (total > 4 * total[off].std(ddof=1)) & ((phase < 0.16) | (phase > 0.70))
    cov = np.array([np.cov(profiles[1:3, j][:, off]) for j in range(len(freq))])
    lag = [
        float(np.corrcoef(s[:-1], s[1:])[0, 1])
        for j in range(8)
        for s in profiles[1:3, j][:, off]
    ]
    return dict(
        freq=freq,
        phase=(phase[None, on] + (rotations - shift)[:, None] / n) * 2 * np.pi,
        data=profiles[1, :, on].T + 1j * profiles[2, :, on].T,
        cov=cov,
        gate=phase[on],
        off_bins=int(off.sum()),
        noise_lag=lag,
        shift=shift,
    )


def meerkat(dataset, zeta, channels=tuple(range(8)), fixed_alpha=None, split=False):
    channels = list(channels)
    phase = dataset["phase"][channels]
    signal = dataset["data"][channels]
    cov = dataset["cov"][channels]
    # Separate the sharp main peak near phase zero from the earlier components.
    groups = (
        np.where((dataset["gate"] > 0.955) | (dataset["gate"] < 0.12), 1, 0)
        if split
        else np.zeros(len(dataset["gate"]), dtype=int)
    )
    n_groups = max(groups) + 1
    var = cov.trace(axis1=1, axis2=2) / 2
    constant = (abs(signal) ** 2 / var[:, None]).sum()
    best = None
    for hand in (1, -1):

        def rot(alpha, origin):
            return direction(phase, zeta * DEG, alpha * DEG, origin * DEG, hand)

        def preview(x):
            u = rot(*x)
            v = (signal * u.conj()) ** 2 / var[:, None]
            k = np.stack(
                [v[:, groups == g].sum(axis=1) for g in range(n_groups)], axis=1
            ).ravel()
            return (constant - np.sum(abs(k))) / 2, np.angle(k) / 4

        def residual(x):
            alpha, origin, offset = (
                (fixed_alpha, x[0], x[1:])
                if fixed_alpha is not None
                else (x[0], x[1], x[2:])
            )
            u = rot(alpha, origin) * np.exp(
                2j * offset.reshape(len(channels), n_groups)[:, groups] * DEG
            )
            a, b = -u.imag, u.real
            v = (
                cov[:, 0, 0, None] * a * a
                + 2 * cov[:, 0, 1, None] * a * b
                + cov[:, 1, 1, None] * b * b
            )
            return ((a * signal.real + b * signal.imag) / np.sqrt(v)).ravel()

        grid = (
            start_grid(zeta, -17.0)
            if fixed_alpha is None
            else (np.array([fixed_alpha, phi]) for phi in np.arange(-180.0, 180.0, 2.0))
        )
        candidates = starts([(preview(x)[0], x) for x in grid])
        for alpha, origin in candidates:
            offset = preview((alpha, origin))[1] / DEG
            initial = (
                [origin, *offset]
                if fixed_alpha is not None
                else [alpha, origin, *offset]
            )
            lo = np.full(len(initial), -900.0)
            hi = -lo
            if fixed_alpha is None:
                lo[0], hi[0] = 0.01, 179.99
            opt = least_squares(
                residual, initial, bounds=(lo, hi), ftol=3e-11, xtol=3e-11, max_nfev=150
            )
            square = float(opt.fun @ opt.fun)
            a, o, offset = (
                (fixed_alpha, opt.x[0], opt.x[1:])
                if fixed_alpha is not None
                else (opt.x[0], opt.x[1], opt.x[2:])
            )
            # alpha and 180-alpha with origin+180 are identical PA tracks.
            if a > 90:
                a, o = 180 - a, o + 180
            if best is None or square < best["chi2"]:
                best = dict(
                    chi2=square,
                    dof=phase.size - len(initial),
                    alpha_deg=float(a),
                    origin_deg=float(o % 360),
                    pa_zero_deg=list(offset % 90),
                    hand=hand,
                )
    return best


def injected_track(dataset, zeta, fit):
    """Project the observed Q,U onto a known track with signed, profiled amplitudes."""
    c = dataset["cov"]
    u = direction(
        dataset["phase"],
        zeta * DEG,
        fit["alpha_deg"] * DEG,
        fit["origin_deg"] * DEG,
        fit["hand"],
    )
    u *= np.exp(2j * np.array(fit["pa_zero_deg"])[:, None] * DEG)
    a, b = u.real, u.imag
    q, v = dataset["data"].real, dataset["data"].imag
    wa = c[:, 1, 1, None] * a - c[:, 0, 1, None] * b
    wb = c[:, 0, 0, None] * b - c[:, 0, 1, None] * a
    amplitude = (wa * q + wb * v) / (a * wa + b * wb)
    return dict(dataset, data=u * amplitude)


def run(data, inclinations):
    d = meerkat_data(data)
    result = dict(
        frequencies_MHz=d["freq"].tolist(),
        intensity_gate_cycles=d["gate"].tolist(),
        off_bins=d["off_bins"],
        offpulse_lag1=d["noise_lag"],
        dispersion_shift_bins=d["shift"].tolist(),
    )
    for name in ("effelsberg", "meerkat", "lower_four", "upper_four"):
        if name == "effelsberg":
            fit = lambda z: effelsberg(data, z)
        else:
            channels = {
                "meerkat": range(8),
                "lower_four": range(4),
                "upper_four": range(4, 8),
            }[name]
            fit = lambda z: meerkat(d, z, channels)
        result[name] = [fit(z) for z in inclinations]
    i0, i1 = inclinations
    result["meerkat_light_with_heavy_alpha"] = meerkat(
        d, i1, fixed_alpha=result["meerkat"][0]["alpha_deg"]
    )
    result["effelsberg_at_meerkat_alpha"] = [
        effelsberg(data, i, fixed_alpha=r["alpha_deg"])
        for i, r in zip(inclinations, result["meerkat"])
    ]
    result["meerkat_at_effelsberg_alpha"] = [
        meerkat(d, i, fixed_alpha=r["alpha_deg"])
        for i, r in zip(inclinations, result["effelsberg"])
    ]
    coarse = meerkat_data(data, width=8)
    result["eight_bin_averages"] = [meerkat(coarse, i) for i in inclinations]
    result["separate_component_angles"] = [
        meerkat(d, i, split=True) for i in inclinations
    ]
    synthetic = injected_track(d, i0, result["meerkat"][0])
    result["heavy_mass_injection"] = [meerkat(synthetic, i) for i in inclinations]
    return result
