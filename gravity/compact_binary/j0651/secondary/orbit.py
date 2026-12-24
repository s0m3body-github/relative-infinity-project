"""Circular binary predictions directly in the two projected velocities and eclipse shape."""

from math import pi, radians, sin, sqrt

from .. import records as eclipses
from ...strong_fall.moving_shell.stress import records as stress
from ...strong_fall.moving_shell.stress.delay import impedance
from ...strong_fall.moving_shell.stress.delay.structure.stellar import LEGACY_PAIR

C_KMS = 299792.458


def early_clock():
    early = [row for row in eclipses.timing("journal") if row.epoch < 30000]
    zero = eclipses.Eclipse("origin", 0, 0, 0)
    fit = eclipses.calibrate(early, [zero], float(eclipses.DISPLAY_PERIOD))
    period = float(eclipses.DISPLAY_PERIOD) + fit["period_correction"]
    t0 = 2450000 + float(eclipses.DISPLAY_DAY) + fit["linear"][0] / eclipses.DAY
    return t0, period


def projected_orbit(k1, k2, inclination):
    if min(k1, k2) <= 0 or not 0 < inclination <= 90:
        raise ValueError(
            "Use positive amplitudes and an inclination in (0, 90] degrees"
        )
    return (k1 + k2) / (C_KMS * sin(radians(inclination)))


def primary_mass(period, k1, k2, inclination):
    if period <= 0:
        raise ValueError("Use a positive period in seconds")
    speed = projected_orbit(k1, k2, inclination)
    return period * speed**3 * (k2 / (k1 + k2)) / (2 * pi * eclipses.T_SUN)


def cut_velocity(period, mass, k1, inclination):
    if mass <= 0:
        raise ValueError("Use a positive stellar mass")
    lo, hi = 0.0, k1
    while primary_mass(period, k1, hi, inclination) < mass:
        hi *= 2
    for _ in range(56):
        mid = (lo + hi) / 2
        if primary_mass(period, k1, mid, inclination) < mass:
            lo = mid
        else:
            hi = mid
    return (lo + hi) / 2


def optical_decay(k1, k2, inclination, r1, r2, spin, *, stars=LEGACY_PAIR):
    """Velocities in km/s, fractional radii in units of separation, decay in s/s."""
    speed = projected_orbit(k1, k2, inclination)
    if min(r1, r2) < 0 or not 0 <= spin <= 1:
        raise ValueError("Use nonnegative radii and zero to synchronous feedback")
    f1, f2 = k2 / (k1 + k2), k1 / (k1 + k2)
    first, second = stars
    feedback = (
        0.6
        * spin
        * (first.spin_radius(r1) ** 2 / f2 + second.spin_radius(r2) ** 2 / f1)
    )
    if feedback >= 1:
        raise ValueError("The binding-energy slope must be positive")
    prompt = -(192 * pi / 5) * speed**5 * f1 * f2 / (1 - feedback)
    t1 = first.time_scale() * sqrt(5 * r1**3 / (4 * f1))
    t2 = second.time_scale() * sqrt(5 * r2**3 / (4 * f2))
    h = impedance.transfer(1, f1, f2, t1, t2)
    old = impedance.amplitude(1, f1, f2, t1, t2, 0.25)
    native = prompt * stress.relative_power()
    return dict(
        reference=prompt, candidate=native * abs(h) ** 2, quarter=native * abs(old) ** 2
    )


def slope_floor(k1, lo, hi, r1, r2, rule, *, stars=LEGACY_PAIR):
    """Lower log-rate derivative per km/s on a velocity interval for every allowed spin."""
    # The primary mass fraction increases with K2. Outside the shared calibration
    # r1,r2 and k1 need their own bounds.
    f = (lo / (k1 + lo), hi / (k1 + hi))
    f2 = (1 - f[1], 1 - f[0])
    df = k1 / (k1 + lo) ** 2
    first, second = stars
    sr1, sr2 = first.spin_radius(r1), second.spin_radius(r2)
    feedback = 0.6 * (sr1 * sr1 / f2[0] + sr2 * sr2 / f[0])
    db = 0.6 * max(abs(sr1 * sr1 / k1 - sr2 * sr2 * k1 / k**2) for k in (lo, hi))
    base = 1 / hi + 3 / (k1 + hi) - db / (1 - feedback)
    if rule == "reference":
        return base
    beta = 0.25
    dbeta = 0.0
    if rule == "candidate":
        beta = max(((k1 - k) / (2 * (k1 + k))) ** 2 for k in (lo, hi))
        dbeta = k1 * max(abs(k1 - lo), abs(k1 - hi)) / (k1 + lo) ** 3
    phi1 = 4 * pi * sqrt(5 * r1**3 / (4 * f[0])) * first.time_scale()
    phi2 = 4 * pi * sqrt(5 * r2**3 / (4 * f2[0])) * second.time_scale()
    dphase = df * (2 + f2[1] * phi1 / (2 * f[0]) + f[1] * phi2 / (2 * f2[0]))
    return base - 2 * (2 * dbeta + beta * dphase) / (1 - 2 * beta)


def forecast(*, stars=LEGACY_PAIR):
    """Invert only the frozen clock band, at fixed published central eclipse geometry."""
    from itertools import product
    import json
    from ...strong_fall.moving_shell.stress.delay import impedance_records as prior

    source = json.loads((prior.HERE / "results/impedance.json").read_text())["cases"][0]
    t0, period = early_clock()
    axis = (
        eclipses.T_SUN * (eclipses.M1 + eclipses.M2) * (period / (2 * pi)) ** 2
    ) ** (1 / 3)
    r1, r2 = [r * eclipses.R_SUN_SECONDS / axis for r in (eclipses.R1, eclipses.R2)]
    inc, k1 = 84.4, 616.9
    band = [source["metrics"][k] for k in ("observed_low", "observed_high")]

    def rates(k2, spin):
        return {
            k: v * 1e12
            for k, v in optical_decay(k1, k2, inc, r1, r2, spin, stars=stars).items()
        }

    def root(key, spin, target):
        low, high = 230.0, 510.0
        if not rates(low, spin)[key] > target > rates(high, spin)[key]:
            raise ValueError("The chosen velocity bracket does not span the clock rate")
        for _ in range(55):
            mid = (low + high) / 2
            if rates(mid, spin)[key] > target:
                low = mid
            else:
                high = mid
        return (low + high) / 2

    windows = {
        key: [root(key, 1, band[1]), root(key, 0, band[0])]
        for key in ("quarter", "candidate", "reference")
    }
    exclusive = {
        "reference": [windows["reference"][0], windows["candidate"][0]],
        "candidate": [windows["reference"][1], windows["candidate"][1]],
    }
    floors = {
        key: min(
            slope_floor(k1, k, k + 1, r1, r2, key, stars=stars) for k in range(230, 510)
        )
        - 1e-12
        for key in windows
    }
    if min(floors.values()) <= 0:
        raise ArithmeticError(
            "Velocity roots require a positive rate slope on the search interval"
        )
    cap = cut_velocity(period, 0.255, k1, inc)
    competitors = [
        cut_velocity(period, 0.255, k, i)
        for k, i in product((606.9, 626.9), (79.8, 89.0))
    ]
    v_g = 10**6.76 * period * r1 * r1 * sin(radians(inc)) / (2 * pi * 1e5)
    return dict(
        period_s=period,
        t0_bjd=t0,
        fractional_radii=[r1, r2],
        inclination_deg=inc,
        k1_kms=k1,
        observed_band_1e12=band,
        velocity_windows_kms=windows,
        exclusive_window_midpoint_and_max_gaussian_sd_kms={
            k: [(lo + hi) / 2, (hi - lo) / (2 * 1.96)]
            for k, (lo, hi) in exclusive.items()
        },
        velocity_domain_kms=[230, 510],
        minimum_log_rate_slope_per_kms=floors,
        cap_kms_central=cap,
        cap_corner_range_kms=[min(competitors), max(competitors)],
        atmosphere_velocity_kms_with_fixed_shape=v_g,
        atmosphere_range_one_logg_error=[v_g * 10**-0.04, v_g * 10**0.04],
        rates_1e12={
            str(k): [rates(k, spin) for spin in (0, 1)] for k in (305.0, cap, 331.1)
        },
    )


if __name__ == "__main__":
    import argparse
    import json
    from pathlib import Path

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    (args.out / "optical-forecast.json").write_text(
        json.dumps(forecast(), indent=2) + "\n"
    )
