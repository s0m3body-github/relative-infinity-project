"""Fit a fixed CMB-direction clock-rate template to the 2023 NPL/PTB Yb+ data.

Run from the project directory with numpy, scipy, astropy and pyyaml installed.
Pass --plot PATH to save the coefficient comparison (requires matplotlib).
"""
import argparse
from hashlib import file_digest
from pathlib import Path
from zipfile import ZipFile

import numpy as np
import yaml
from astropy import units as u
from astropy.coordinates import EarthLocation, get_body_barycentric, get_body_barycentric_posvel
from astropy.time import Time
from astropy.utils import iers
from scipy.stats import t as student_t

ARCHIVE = Path(__file__).parent / "zenodo-16539534.zip"
PAIR = "NPL_YbE3-PTB_Yb_CombKnoten"
C = 299_792_458
DAY = 86400
# Approximate laboratory geodetic longitude, latitude (degrees), height (m).
NPL = EarthLocation.from_geodetic(-0.342*u.deg, 51.425*u.deg, 25*u.m)
PTB = EarthLocation.from_geodetic(10.46*u.deg, 52.30*u.deg, 80*u.m)


def read_pair():
    with ARCHIVE.open("rb") as infile:
        if file_digest(infile, "md5").hexdigest() != "d72833aa30a5f43f500ca111329bf412":
            raise ValueError("Archive checksum differs from the Zenodo record")
    with ZipFile(ARCHIVE) as archive:
        metadata = yaml.safe_load(archive.read(f"{PAIR}/{PAIR}.yml"))[0]
        days = sorted(name for name in archive.namelist()
                      if name.startswith(PAIR + "/") and name.endswith(".dat"))
        rows = np.vstack([np.loadtxt(archive.open(name), usecols=(0, 1, 2),
                                     ndmin=2) for name in days])
    mjd, frequency, flag = rows.T
    keep = flag != 0
    if not np.isfinite(rows[keep]).all():
        raise ValueError("Non-finite valid record")
    seconds = np.rint(mjd[keep] * DAY).astype(np.int64)
    if np.any(np.diff(seconds) <= 0):
        raise ValueError("Timestamps out of order or duplicated")
    correction = float(metadata["grsB"])
    print(f"{len(days)} files, {len(rows)} rows, {len(seconds)} valid seconds, "
          f"{sum(~keep)} flagged invalid")
    return seconds, frequency[keep] + correction


def physical_template(seconds):
    """GCRS site velocities, barycentric Earth velocity, and degree-two tides."""
    iers.conf.auto_download = False
    grid = np.arange(seconds[0] // 300 * 300, seconds[-1] + 301, 300)
    time = Time(grid / DAY, format="mjd", scale="utc")
    earth, orbit = get_body_barycentric_posvel("earth", time)
    ra, dec = np.radians([15 * (11 + 11/60 + 36/3600), -(6 + 54/60)])
    apex = np.array([np.cos(ra)*np.cos(dec), np.sin(ra)*np.cos(dec), np.sin(dec)])
    velocity = orbit.xyz.to_value(u.m/u.s) + 369_000 * apex[:, None]
    npl_pos, npl_vel = NPL.get_gcrs_posvel(time)
    ptb_pos, ptb_vel = PTB.get_gcrs_posvel(time)
    delta_v = (npl_vel.xyz - ptb_vel.xyz).to_value(u.m/u.s)
    template = 2 * np.sum(velocity * delta_v, axis=0) / C**2
    npl_r, ptb_r = (p.xyz.to_value(u.m) for p in (npl_pos, ptb_pos))
    tide = np.zeros(len(grid))
    for name, gm in [("moon", 4.9028e12), ("sun", 1.3271244e20)]:
        body = (get_body_barycentric(name, time) - earth).xyz.to_value(u.m)
        radius = np.linalg.norm(body, axis=0)
        direction = body / radius
        def quadrupole(site):
            return 3 * np.sum(site * direction, axis=0)**2 - np.sum(site**2, axis=0)
        # A higher positive geodetic potential lowers proper frequency.
        tide -= 0.69 * gm * (quadrupole(npl_r) - quadrupole(ptb_r)) / (2*radius**3*C**2)
    return tuple(np.interp(seconds, grid, value) for value in (template, tide))


def center_by_day(matrix, day):
    result = matrix.copy()
    for d in np.unique(day):
        mask = day == d
        result[mask] -= result[mask].mean(axis=0)
    return result


def fit(y, predictors, day, block_days=1):
    """Within-day fixed effects and a delete-calendar-block jackknife on the slope."""
    matrix = center_by_day(np.column_stack([*predictors, y]), day)
    x = matrix[:, :-1]
    groups = (day - day.min()) // block_days
    # Small normal equations per block permit resampling without treating seconds
    # as independent.
    blocks = [matrix[groups == g].T @ matrix[groups == g] for g in np.unique(groups)]
    gram = sum(blocks)
    def slope(cross):
        return np.linalg.solve(cross[:-1, :-1], cross[:-1, -1])[0]
    estimate = slope(gram)
    omit = np.array([slope(gram - block) for block in blocks])
    n = len(omit)
    se = np.sqrt((n-1) / n * np.sum((omit - omit.mean())**2))
    half = student_t.ppf(0.975, n-1) * se
    # Information left in the directional predictor after fitting nuisance terms.
    target = x[:, 0]
    if x.shape[1] > 1:
        target = target - x[:, 1:] @ np.linalg.lstsq(x[:, 1:], target, rcond=None)[0]
    fraction = (target @ target) / (x[:, 0] @ x[:, 0])
    return estimate, se, half, fraction, omit


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--plot", type=Path)
    args = parser.parse_args()
    sec, frequency = read_pair()
    day = sec // DAY
    print(f"{Time(sec[0]/DAY, format='mjd').iso} to {Time(sec[-1]/DAY, format='mjd').iso}; "
          f"{len(np.unique(day))} UTC days; corrected mean {frequency.mean():.5e}")
    q, tide = physical_template(sec)
    # Units: y in 1e-18 fractional frequency, fitted coefficient in 1e-8.
    x = q * 1e10
    y = (frequency - tide) * 1e18
    phase = 2*np.pi*(sec % DAY)/DAY
    solar = [np.sin(phase), np.cos(phase)]
    controls = [x, *solar]
    summer_time = sec >= round(Time("2023-03-26T01:00:00", scale="utc").mjd * DAY)
    split_solar = [*controls, *(column * summer_time for column in solar)]
    print(f"Template range {q.min():.4e} to {q.max():.4e}; "
          f"modelled differential tide range {tide.min():.4e} to {tide.max():.4e}")
    fits = [
        ("Directional term alone", fit(y, [x], day)),
        ("Directional + solar day", fit(y, controls, day)),
        ("Without body-tide correction", fit(frequency*1e18, controls, day)),
        ("Two-day uncertainty blocks", fit(y, controls, day, 2)),
        ("Separate solar terms after DST", fit(y, split_solar, day)),
    ]
    for name, (estimate, se, half, fraction, omit) in fits:
        print(f"{name}: alpha/1e-8 = {estimate:.4f}, SE {se:.4f}, "
              f"approx 95% [{estimate-half:.4f}, {estimate+half:.4f}], "
              f"information retained {fraction:.5f}, omit range [{min(omit):.4f}, {max(omit):.4f}]")
    injected = fit(y + 3*x, controls, day)[0]
    np.testing.assert_allclose(injected - fits[1][1][0], 3, atol=1e-7)
    if args.plot:
        import matplotlib.pyplot as plt
        labels = [name for name, _ in fits]
        fig, ax = plt.subplots(figsize=(8.2, 3.4), layout="constrained")
        for i, (_, (est, _, half, _, _)) in enumerate(fits):
            ax.errorbar(est, i, xerr=half, fmt="o", capsize=4,
                        color="#005a78" if i == 1 else "#556777")
        ax.axvline(0, color="#222222", lw=1, linestyle="--")
        ax.set_yticks(range(len(labels)), labels)
        ax.invert_yaxis()
        ax.set_xlabel("Directional coefficient α (units of 10⁻⁸), approximate 95% intervals")
        ax.set_title("NPL and PTB ytterbium clocks, March 2023")
        fig.savefig(args.plot, dpi=160)


if __name__ == "__main__":
    main()
