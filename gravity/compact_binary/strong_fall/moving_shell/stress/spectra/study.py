"""Reproduce the FORS2 profiles, two photometric calibrations and Galactic sightline."""

import argparse
import csv
import json
from pathlib import Path
import xml.etree.ElementTree as ET

import numpy as np
from scipy.optimize import minimize_scalar, least_squares
from . import catalogues, coadd, galaxy, geometry, lines, photometry, reduce, stellar
from .. import optical, records


def write_json(path, value):
    path.write_text(
        json.dumps(value, indent=2, allow_nan=False, default=lambda v: v.item()) + "\n"
    )


def mass_diagnostics(prof, fit, masses):
    t, g = fit["temperature"], fit["log_g"]
    if not (6000 <= t <= 11500 and 5 <= g <= 6.5):
        return
    temp, grav = stellar.physical(t, g)
    m, e = masses.at(t, g)
    fit.update(
        physical_K=temp,
        physical_log_g=grav,
        mass=m,
        grid_se=e,
        decay_fs=records.material(records.PDAYS, m, optical.velocities()["ratio"]),
    )


def broad_search(prof):
    # Find candidate basins on both sides of the Balmer maximum before a local fit.
    ts = np.unique(np.r_[np.arange(7, 16, 0.25), np.arange(16, 24.1, 1.0)])
    gs = np.arange(5.1, 7.86, 0.125)
    v = -6.0
    values = np.array([[prof.chi((t, g, v)) for g in gs] for t in ts])
    basins = []
    for i in range(len(ts)):
        for j in range(len(gs)):
            if values[i, j] != np.min(
                values[max(0, i - 1) : i + 2, max(0, j - 1) : j + 2]
            ):
                continue
            sol = least_squares(
                prof.residual,
                (ts[i], gs[j], v),
                bounds=([7, 5.01, -180], [24, 7.95, 180]),
                x_scale=(0.2, 0.1, 20),
            )
            basins.append(
                [
                    float(2 * sol.cost),
                    float(sol.x[0] * 1000),
                    float(sol.x[1]),
                    float(sol.x[2]),
                ]
            )
    return sorted(basins)


def deletion(out, lib, masses):
    sample = []
    for i in range(9, 35):
        if i == 15:
            continue
        _, fit = lines.measure(out, lib, omit=i)
        v = optical.velocities(exclude_ids=(i,))
        mass = masses.at(fit["temperature"], fit["log_g"])[0]
        sample.append(
            [
                i,
                fit["temperature"],
                fit["log_g"],
                v["ratio"],
                mass,
                records.material(records.PDAYS, mass, v["ratio"]),
            ]
        )
    with (out / "delete-one.csv").open("w", newline="") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(["omitted_id", "T_1D", "log_g_1D", "q", "mass", "decay_fs"])
        writer.writerows(sample)
    series = np.array(sample)[:, 1:]
    cov = np.cov(series, rowvar=False, ddof=0) * (len(series) - 1)
    return dict(
        order=["T_1D", "log_g_1D", "q", "mass", "decay_fs"],
        sd=np.sqrt(np.diag(cov)).tolist(),
        covariance=cov.tolist(),
        correlation=np.corrcoef(series.T).tolist(),
    )


def cross_validate(out, library, masses):
    flux, error, sigma, _ = coadd.combine(out)
    models = library.broaden(sigma)
    summary = {}
    for global_fit, degree in (
        (False, 1),
        (False, 2),
        (False, 3),
        (True, 3),
        (True, 5),
    ):
        p = lines.Profiles(models, flux, error, degree)
        if global_fit:
            p.global_continuum()
        f = p.fit()
        mass_diagnostics(p, f, masses)
        scores = []
        for fold in range(5):
            p.fold = fold
            fit = p.fit()
            pred = p.predict(lines.parameters(fit), held=True)
            scores.append(
                sum(np.sum(((data - mod) / e) ** 2) for _, data, e, mod in pred)
            )
        summary[("global" if global_fit else "per_window") + str(degree)] = dict(
            full_fit=f, withheld_chi2=sum(scores), fold_chi2=scores
        )
    return summary


def go(out, archive):
    out.mkdir(parents=True, exist_ok=True)
    catalogues.retrieve(out)
    if not (out / "extracted.npz").exists():
        reduce.prepare(out, archive)
    if not (out / "controls.npz").exists():
        np.savez(
            out / "controls.npz",
            berv=coadd.barycentric_corrections(),
            response=coadd.throughput(out),
        )
    lib = lines.Library(out)
    masses = stellar.Masses(out)
    prof, main = lines.measure(out, lib)
    mass_diagnostics(prof, main, masses)
    v = optical.velocities()
    q = v["ratio"]
    dq = v["ratio_sd"]
    scale = max(1.0, main["chi2"] / main["dof"])
    controls = {}
    for name, options in [
        ("all_34", dict(sample="all")),
        ("night_1", dict(sample="night1")),
        ("night_2", dict(sample="night2")),
        ("rotated_8", dict(sample="rotated")),
        ("aperture_8", dict(aperture=8)),
        ("eg21", dict(calibration="eg21")),
        ("ltt3218", dict(calibration="ltt")),
        ("no_response", dict(calibration="raw")),
        ("quadratic_continuum", dict(degree=2)),
        ("cubic_continuum", dict(degree=3)),
        ("high_series", dict(groups=(0,))),
        ("low_series", dict(groups=(1, 2, 3))),
        ("core_cut_2A", dict(core_cut=2)),
        ("core_cut_4A", dict(core_cut=4)),
        ("narrow_kernel", dict(sigma_factor=0.75)),
        ("wide_kernel", dict(sigma_factor=1.25)),
        ("resolved_kernel", dict(kernels=True)),
        ("cubic_atmospheres", dict(cubic=True)),
        *[
            (f"rotation_{n}", dict(rotation=n))
            for n in (50, 100, 150, 200, 300, 430, 600)
        ],
    ]:
        p, f = lines.measure(out, lib, **options)
        mass_diagnostics(p, f, masses)
        controls[name] = f
    profile = {}
    for sd in (0, -2, 2):
        profile[str(sd)] = stellar.limits(prof, main, masses, grid_sd=sd)
    t0, g0 = 10180.0, 5.77
    at = minimize_scalar(
        lambda dv: prof.chi((t0 / 1000, g0, dv)), bounds=(-60, 60), method="bounded"
    )
    m, e = masses.at(t0, g0)
    witness = dict(
        temperature=t0,
        log_g=g0,
        shift_km_s=at.x,
        delta_chi2_scaled=(at.fun - main["chi2"]) / scale,
        mass=m,
        q=q - 1.6 * dq,
        q_displacement_sd=-1.6,
        grid_offset=0.0,
        decay_fs=records.material(records.PDAYS, m, q - 1.6 * dq),
    )
    _, obs, _ = records.chime_band()
    required = (float(obs) / records.material(records.PDAYS, 1, q)) ** 0.6
    fixed = {
        name: stellar.fixed_mass(prof, main, masses, m)
        for name, m in [("original", 0.172), ("radio_centre", required)]
    }
    ph = photometry.Photometry(out)
    t, g = main["physical_K"], main["physical_log_g"]
    phot = {
        name: ph.fit(t, g, **options)
        for name, options in [
            ("forced", {}),
            ("detection_means", dict(forced=False)),
            ("sdss", dict(sample="sdss")),
            ("ps1_forced", dict(sample="ps1")),
            ("ps1_detected", dict(sample="ps1", forced=False)),
            ("rv_2.5", dict(rv=2.5)),
            ("rv_3.7", dict(rv=3.7)),
            ("no_floor", dict(band_floor=0.0)),
        ]
    }
    phot["uncorrected_atmosphere"] = ph.fit(main["temperature"], main["log_g"])

    def ln_geo(t1, g1):
        tc, gc = stellar.physical(t1, g1)
        return np.log(ph.fit(tc, gc)["radius_uas"]) + 0.5 * np.log(10) * gc

    t1, g1 = main["temperature"], main["log_g"]
    dt = (ln_geo(t1 + 2, g1) - ln_geo(t1 - 2, g1)) / 4
    dg = (ln_geo(t1, g1 + 0.001) - ln_geo(t1, g1 - 0.001)) / 0.002
    x, y = dt * main["sd_K"], dg * main["sd_dex"]
    phot_sigma = (
        phot["forced"]["radius_se"]
        / phot["forced"]["radius_uas"]
        * max(1.0, phot["forced"]["chi2"] / phot["forced"]["dof"]) ** 0.5
    )
    log_geo_sd = (
        x * x + y * y + 2 * x * y * main["correlation"] + phot_sigma**2
    ) ** 0.5
    with (out / "gaia-dr4-cone.csv").open() as f:
        (gaia,) = csv.DictReader(f)
    if gaia["source_id"] != catalogues.GAIA_ID:
        raise ValueError("Gaia crossmatch changed")
    galaxy.table(out, float(gaia["l"]), float(gaia["b"]), geometry.PERIOD)
    state = dict(
        primary=main,
        controls=controls,
        hot_min=prof.fit(hot=True),
        basins=broad_search(prof),
        mass_contours=profile,
        radio_fit=stellar.joint_timing(prof, main, masses),
        fixed_mass=fixed,
        witness=witness,
        optical_velocity=v,
        photometry=phot,
        geo_log_se=log_geo_sd,
        gaia={
            k: float(gaia[k])
            for k in (
                "parallax",
                "parallax_error",
                "tentative_parallax_bias",
                "ruwe",
                "pmra",
                "pmdec",
            )
        },
        gaia_radio_motion=geometry.conditioned_astrometry(gaia),
        dust_sandf=float(
            ET.parse(out / "dust.xml").findtext(".//refPixelValueSandF").split()[0]
        ),
        delete_one=deletion(out, lib, masses),
        continuum_validation=cross_validate(out, lib, masses),
    )
    correlations = state["delete_one"]["correlation"][2][:2]
    state["radio_fit_correlated"] = stellar.joint_timing(
        prof, main, masses, correlations
    )
    write_json(out / "fits.json", state)
    fits = list(prof.predict(lines.parameters(main)))
    with (out / "line-bins.csv").open("w", newline="") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(["window", "air_A", "relative_flux", "se", "fitted_flux"])
        for j, (w, data, err, mod) in enumerate(fits):
            writer.writerows((j, *row) for row in zip(w, data, err, mod))
    with (out / "input-sha256.csv").open("w", newline="") as f:
        import hashlib

        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(["source_file", "sha256"])
        paths = list((out / "cal").glob("*")) + [
            out / "standards" / i for _, i in coadd.STANDARDS
        ]
        paths += list((out / "standards").glob("ctiostan-*")) + list(
            (out / "filters").glob("*.xml")
        )
        paths += [
            out / name
            for name in (
                "grid_elm_new.tar.gz",
                "elm.tsv",
                "sdss-psf.csv",
                "ps1.csv",
                "forced_mean.csv",
                "mean.csv",
                "gaia-dr4-cone.csv",
            )
        ]
        for path in sorted(paths):
            writer.writerow(
                [path.relative_to(out), hashlib.sha256(path.read_bytes()).hexdigest()]
            )
    return state


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=Path("build/j0348-spectra"))
    parser.add_argument(
        "--archive", type=Path, default=Path("build/directional-stress")
    )
    args = parser.parse_args()
    go(args.out, args.archive)
