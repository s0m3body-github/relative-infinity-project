"""Predict the H-alpha separation in Sirius and compare with the 2018 STIS visit."""

import argparse
import csv
import json
import math
from fractions import Fraction as Q
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from astropy.io import fits
from astropy.time import Time
from scipy.ndimage import gaussian_filter1d
from scipy.optimize import brentq, curve_fit
from stistools.orbit import HSTOrbit

from gravity.static_fields.compare_static_gravity import root_bounds
from gravity.static_fields.hajduch_spherical import vacuum_shells

HERE = Path(__file__).resolve().parent
DATA = HERE / "inputs"
C = 299792.458  # km/s
SOLAR_GM = 132712440000  # nominal km^3 / s^2
SOLAR_RADIUS = 695700  # nominal km
WAVE = 6564.6078  # vacuum angstroms, Joyce section 3.2
PARALLAX_REF = 0.3789
WINDOWS = (7, 11, 15, 19)


def rows(name):
    with (DATA / name).open() as f:
        return list(csv.DictReader(f))


def save_csv(path, records):
    with path.open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=records[0])
        writer.writeheader()
        writer.writerows(records)


def masses(params):
    a, a_A, plx, period = (params[k] for k in ("a", "a_A", "parallax", "period"))
    total = (a / plx) ** 3 / period**2
    mass_B = total * a_A / a
    return total - mass_B, mass_B


def gravity_signals(params):
    # Both angular radii share the same distance as the orbit.
    radii = np.array([params["R_A"], params["R_B"]]) * PARALLAX_REF / params["parallax"]
    x = SOLAR_GM * np.array(masses(params)) / (SOLAR_RADIUS * radii * C**2)
    f = np.sqrt(1 - 2 * x)
    return 2 * C * x / (f * (1 + f))  # stable form of c(1/f - 1)


def relative_velocity(params, year):
    """B minus A, positive receding. The signed node is checked with Lick spectra."""
    a, plx, p, e = (params[k] for k in ("a", "parallax", "period", "e"))
    w, i = np.radians([params["omega"], params["i"]])
    phase = ((year - params["T0"]) / p % 1) * 2 * math.pi
    E = brentq(lambda x: x - e * np.sin(x) - phase, 0, 2 * math.pi)
    nu = np.arctan2(np.sqrt(1 - e**2) * np.sin(E), np.cos(E) - e)
    au_per_year = 149597870.7 / (365.242198781 * 86400)
    K = 2 * math.pi * (a / plx) * au_per_year * np.sin(i) / (p * np.sqrt(1 - e**2))
    return K * (np.cos(nu + w) + e * np.cos(w))


def shell_certificate(data):
    params = {r["key"]: Q(r["value"]) for r in data}
    speed = Q("299792.458")
    records = []
    for star, mass in zip("AB", masses(params), strict=True):
        radius = params["R_" + star] * SOLAR_RADIUS
        length = mass * SOLAR_GM / speed**2
        shell = vacuum_shells([radius, 2 * radius], length)[0]
        lo, hi = root_bounds(1 / shell.clock_squared, 10**24)
        # Earlier common-factor law at the same circumference: x=u/(1+u+u^2/2).
        x = length / radius
        low, high = Q(0), Q(1)
        for _ in range(100):
            mid = (low + high) / 2
            if mid < x * (1 + mid + mid**2 / 2):
                low = mid
            else:
                high = mid
        old_lo, old_hi = [1 + u + u**2 / 2 for u in (low, high)]
        records.append(
            {
                "star": star,
                "mass_solar": float(mass),
                "compactness": str(x),
                "redshift_low": str(lo - 1),
                "redshift_high": str(hi - 1),
                "cz_kms": float(speed * ((lo + hi) / 2 - 1)),
                "earlier_minus_shell_low_mps": float(1000 * speed * (old_lo - hi)),
                "earlier_minus_shell_high_mps": float(1000 * speed * (old_hi - lo)),
            }
        )
    return records


def flight_velocity(root, shutters, header):
    """Average apparent geocentric velocity over actual shutter openings."""
    orbit = HSTOrbit(str(DATA / (root + "_spt.fits")))
    ra, dec = np.radians([header["RA_TARG"], header["DEC_TARG"]])
    direction = np.array(
        [np.cos(ra) * np.cos(dec), np.sin(ra) * np.cos(dec), np.sin(dec)]
    )
    rv, mids, weights = [], [], []
    for s in shutters:
        if s["root"] != root:
            continue
        start, end = float(s["start_utc_mjd"]), float(s["end_utc_mjd"])
        grid = [start, (start + end) / 2, end]
        values = [-np.dot(orbit.getPos(t)[1], direction) for t in grid]
        rv.append(np.dot(values, [1, 4, 1]) / 6)
        mids.append(grid[1])
        weights.append(float(s["exptime_s"]))
    return float(np.average(rv, weights=weights)), float(
        np.average(mids, weights=weights)
    )


def line_fit(wave, flux, pivot, width, sloping=False):
    inside = abs(wave - pivot) <= width / 2
    x, y = wave[inside] - pivot, flux[inside]
    scale = np.median(y)
    y = y / scale

    def model(x, offset, continuum, depth, half_width, *slope):
        return (
            continuum
            - depth / (1 + ((x - offset) / half_width) ** 2)
            + (slope[0] * x if slope else 0)
        )

    start = [0.0, max(y), max(y) - min(y), 1.0]
    low, high = [-2.5, 0, 0, 0.15], [2.5, 6, 6, 30]
    if sloping:
        start.append(0.0)
        low.append(-0.2)
        high.append(0.2)
    params, _ = curve_fit(model, x, y, p0=start, bounds=(low, high), maxfev=2000)
    offset, _, depth, half_width = params[:4]
    shift = x - offset
    shape = 1 / (1 + (shift / half_width) ** 2)
    columns = [
        -2 * depth * shift * shape**2 / half_width**2,
        np.ones_like(x),
        -shape,
        -2 * depth * shift**2 * shape**2 / half_width**3,
    ]
    if sloping:
        columns.append(x)
    # Differential of the unweighted fit. The same pixel can enter all four windows.
    influence = np.zeros_like(wave)
    influence[inside] = np.linalg.pinv(np.column_stack(columns))[0] / scale
    return pivot + offset, influence


def spectra(out):
    shutters = rows("shutters.csv")
    exposure_results, windows = [], []
    for r in rows("exposures.csv"):
        root = r["root"]
        (path,) = [*DATA.glob(root + "_sx1.fits"), *DATA.glob(root + "_x1d.fits")]
        with fits.open(path) as h:
            primary, record = h[0].header, h[1].data[0]
            assert (
                primary["HELCORR"] == "COMPLETE"
                and primary["TARGNAME"] == "SIRIUS-" + r["star"]
            )
            hst, mjd = flight_velocity(root, shutters, primary)
            slit = float(r["slit_offset_kms"])
            # Along-slit dither offsets average to zero within each target/position.
            slit_geom = (
                primary["POSTARG2"]
                / 0.05
                * math.tan(math.radians(0.35))
                * 0.56
                * C
                / WAVE
            )
            rawwave = record["WAVELENGTH"].astype(float)
            flux = record["FLUX"].astype(float)
            mask = (abs(rawwave - WAVE) < 25) & np.isfinite(flux) & (flux > 0)
            wave = rawwave[mask] / (1 + (hst + slit) / C)
            flux = flux[mask]
            core = abs(wave - WAVE) < 5
            pivot = wave[core][np.argmin(gaussian_filter1d(flux, 1.0)[core])]
            fits_by_width = []
            influences = []
            for width in WINDOWS:
                results = [line_fit(wave, flux, pivot, width, s) for s in (False, True)]
                centres = [result[0] for result in results]
                influences.append(results[0][1])
                windows.append(
                    {
                        "root": root,
                        "star": r["star"],
                        "position": r["position"],
                        "width_AA": width,
                        "flat_AA": centres[0],
                        "sloping_AA": centres[1],
                    }
                )
                fits_by_width.append(centres)
            avg = np.mean(fits_by_width, axis=0)
            pixel_se = np.linalg.norm(
                np.mean(influences, axis=0) * record["ERROR"][mask]
            )
            flagged = int(
                np.count_nonzero(record["DQ"][mask][abs(wave - pivot) < 9.5] & 256)
            )
            exposure_results.append(
                {
                    "root": root,
                    "star": r["star"],
                    "position": r["position"],
                    "shutter_mid_mjd": mjd,
                    "year": Time(mjd, format="mjd", scale="utc").byear,
                    "hst_paper_kms": float(r["hst_shift_kms"]),
                    "hst_orbit_kms": hst,
                    "slit_paper_kms": slit,
                    "slit_geometry_kms": slit_geom,
                    "helio_pipeline_kms": h[1].header["V_HELIO"],
                    "saturated_core_bins": flagged,
                    "paper_AA": float(r["lambda_AA"]),
                    "paper_window_error_AA": float(r["window_error_AA"]),
                    "flux_AA": avg[0],
                    "sloping_AA": avg[1],
                    "conditional_pixel_error_AA": pixel_se,
                }
            )
    save_csv(out / "exposures.csv", exposure_results)
    save_csv(out / "fit_windows.csv", windows)
    return exposure_results


def mean_for(group, star, key):
    return np.mean([r[key] for r in group if r["star"] == star])


def prediction(params, group):
    ga, gb = gravity_signals(params)
    mass_a, mass_b = masses(params)
    scale = {"B": mass_a / (mass_a + mass_b), "A": -mass_b / (mass_a + mass_b)}

    def mean_rv(star):
        return scale[star] * np.mean(
            [relative_velocity(params, r["year"]) for r in group if r["star"] == star]
        )

    rel = mean_rv("B") - mean_rv("A")
    return np.array([ga, gb, rel, gb - ga + rel])


def main(out):
    out.mkdir(parents=True, exist_ok=True)
    pars = rows("astrometry.csv")
    p = {r["key"]: float(r["value"]) for r in pars}
    cert = shell_certificate(pars)
    save_csv(out / "finite_shells.csv", cert)
    np.testing.assert_allclose(
        [r["cz_kms"] for r in cert], gravity_signals(p), rtol=1e-13
    )
    exp = spectra(out)
    lick = rows("lick.csv")
    measured = np.array([float(r["v_A_kms"]) for r in lick])
    primary = (
        -p["a_A"]
        / p["a"]
        * np.array([relative_velocity(p, float(r["year"])) for r in lick])
    )
    node = []
    for sign in [1, -1]:
        offset = np.mean(measured - sign * primary)
        node.append(
            {
                "sign": sign,
                "offset": offset,
                "rms_kms": float(np.std(measured - sign * primary)),
            }
        )
    save_csv(out / "node_check.csv", node)
    assert node[0]["rms_kms"] < node[1]["rms_kms"]
    comparisons, uncertainties, calibration = [], [], []
    for ap in rows("apertures.csv"):
        pos = ap["position"]
        group = [r for r in exp if r["position"] == pos]
        ga, gb, rv, pred = prediction(p, group)
        a_obs = mean_for(group, "A", "paper_AA")
        obs = float(ap["delta_AA"]) * C / a_obs
        # First-order forecast for the vacuum wavelength difference.
        wave = pred * WAVE / C
        sensitivities = []
        for item in pars:
            key = item["key"]
            sigma = float(item["sigma"])
            # Use quoted radius errors at fixed distance (conservative if parallax included).
            high, low = p.copy(), p.copy()
            high[key] += sigma
            low[key] -= sigma
            dp = (prediction(high, group) - prediction(low, group)) / 2
            sensitivities.append(dp)
            uncertainties.append(
                {
                    "position": pos,
                    "input": key,
                    "diff_kms": dp[-1],
                    "gravity_A_kms": dp[0],
                    "gravity_B_kms": dp[1],
                    "orbit_kms": dp[2],
                }
            )
        cov = np.array(sensitivities).T @ np.array(sensitivities)
        pred_se = math.sqrt(cov[-1, -1])
        relgrav = gb - ga
        alpha = (obs - rv) / relgrav
        phot_se = float(ap["error_AA"]) * C / a_obs
        prop = sum(
            ((d[2] + alpha * (d[1] - d[0])) / relgrav) ** 2 for d in sensitivities
        )
        alpha_se = math.sqrt((phot_se / relgrav) ** 2 + prop)
        alt = p.copy()
        alt["R_B"] = 0.00803
        sig_each = math.sqrt(
            sum(
                (
                    r["paper_window_error_AA"]
                    / sum(k["star"] == r["star"] for k in group)
                )
                ** 2
                for r in group
            )
        )
        pix_se = math.sqrt(
            sum(
                (
                    r["conditional_pixel_error_AA"]
                    / sum(k["star"] == r["star"] for k in group)
                )
                ** 2
                for r in group
            )
        )
        base_var = math.hypot(pred_se, phot_se) ** 2
        absolute_scale = {"E1": 5.1, "Centre": 1.3}[pos]
        for rho in (1.0, 0.5, 0.0):
            cal_se = absolute_scale * math.sqrt(2 * (1 - rho))
            calibration.append(
                {
                    "position": pos,
                    "assumed_AB_correlation": rho,
                    "adopted_absolute_scale_kms": absolute_scale,
                    "differential_calibration_scale_kms": cal_se,
                    "conditional_residual_scale_kms": math.sqrt(base_var + cal_se**2),
                    "conditional_alpha_se": math.hypot(alpha_se, cal_se / relgrav),
                    "absolute_residual_allowed_by_1kms_line_bias_min": max(
                        0, abs(obs - pred) - 1.0
                    ),
                    "absolute_residual_allowed_by_1kms_line_bias_max": abs(obs - pred)
                    + 1.0,
                }
            )
        comparisons.append(
            {
                "position": pos,
                "grav_A_kms": ga,
                "grav_B_kms": gb,
                "orb_B_minus_A_kms": rv,
                "predicted_kms": pred,
                "predicted_AA": wave,
                "formal_prediction_sigma_kms": pred_se,
                "observed_AA": float(ap["delta_AA"]),
                "observed_sigma_AA": float(ap["error_AA"]),
                "observed_kms": obs,
                "residual_kms": obs - pred,
                "conditional_residual_sigma_kms": math.hypot(pred_se, phot_se),
                "inferred_B_kms": obs - rv + ga,
                "paper_B_kms": float(ap["vgrav_paper_kms"]),
                "alpha": alpha,
                "alpha_formal_se": alpha_se,
                "flux_refit_AA": mean_for(group, "B", "flux_AA")
                - mean_for(group, "A", "flux_AA"),
                "sloping_refit_AA": mean_for(group, "B", "sloping_AA")
                - mean_for(group, "A", "sloping_AA"),
                "refit_conditional_pixel_sigma_AA": pix_se,
                "window_error_sensitivity_AA": sig_each,
                "alt_radius_prediction_kms": prediction(alt, group)[-1],
            }
        )
    save_csv(out / "comparison.csv", comparisons)
    save_csv(out / "sensitivity.csv", uncertainties)
    save_csv(out / "calibration_sensitivity.csv", calibration)
    figure(out, comparisons)
    return comparisons


def figure(out, comparisons):
    fig, ax = plt.subplots(figsize=(8, 3.45), layout="constrained")
    for j, r in enumerate(comparisons):
        y = 1 - j
        ax.errorbar(
            r["predicted_AA"],
            y + 0.13,
            xerr=r["formal_prediction_sigma_kms"] * WAVE / C,
            fmt="s",
            color="#16555b",
            label="Shell prediction, input errors" if j == 0 else None,
        )
        ax.errorbar(
            r["observed_AA"],
            y - 0.02,
            xerr=r["observed_sigma_AA"],
            fmt="o",
            color="#994629",
            label="Published line separation" if j == 0 else None,
        )
        ax.plot(
            r["flux_refit_AA"],
            y - 0.17,
            "D",
            color="#47558c",
            label="Archive flux fit" if j == 0 else None,
        )
    ax.set(
        yticks=[0, 1],
        yticklabels=["Centre", "E1"],
        xlabel="Hydrogen-line separation, B minus A (Å)",
        ylim=(-0.7, 1.48),
    )
    ax.legend(loc="lower left", fontsize=8, ncol=3)
    ax.grid(axis="x", alpha=0.2)
    fig.savefig(out / "comparison.png", dpi=180)
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True)
    print(json.dumps(main(parser.parse_args().out), indent=2))
