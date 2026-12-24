"""Published eclipse measurements compared with the smooth Hajduch and GR branches."""

from statistics import NormalDist, mean

from gravity.orbits.mercury.orbit import field_ppn
from simulator.evidence import Reading, Score, paired_report, rms

from . import eclipse


def _quoted_scale(row):
    kind = row["error_kind"]
    error = float(row["quoted_error"])
    if kind == "probable_arcsec":
        return error / NormalDist().inv_cdf(0.75)
    if kind == "fractional":
        return error * float(row["limb_arcsec"])
    if kind == "sigma_arcsec":
        return error
    raise ValueError(f"Unknown uncertainty convention {kind}")


def limb_report(gamma=None):
    if gamma is None:
        _, gamma = field_ppn()
    table = eclipse.read_table("limb_measurements.csv")
    primary = [r for r in table if r["error_kind"] != "unreported"]
    readings = [
        Reading(r["setting"], float(r["limb_arcsec"]), _quoted_scale(r)) for r in primary
    ]
    h = eclipse.shift_arcsec(eclipse.ppn_limb(gamma))
    s = eclipse.shift_arcsec(eclipse.schwarzschild_limb())

    def score(limb):
        worst = max(abs((limb - r.value) / r.standard_error) for r in readings)
        return Score([limb] * len(readings), worst <= 2,
                     {"limb_arcsec": limb, "max_abs_residual_in_error_units": worst})

    report = paired_report(
        "solar-eclipse-deflection", ", ".join(dict.fromkeys(r["source"] for r in primary)),
        "Each published limb coefficient with a quoted uncertainty must agree within two converted error units.",
        "Leading Schwarzschild null-geodesic deflection", "arcsec", readings, score(h), score(s),
        family="Solar gravitational optics",
    )
    for point, row in zip(report["comparison"]["points"], primary, strict=True):
        scale = point["observed_se"]
        point.update(
            date=row["date"], source=row["source"], error_kind=row["error_kind"],
            quoted_error=float(row["quoted_error"]),
            hajduch_residual_in_error_units=point["hajduch_minus_observed"] / scale,
            standard_residual_in_error_units=point["standard_minus_observed"] / scale,
        )

    sensitivity = []
    for row in table:
        if row["error_kind"] == "unreported":
            value = float(row["limb_arcsec"])
            sensitivity.append({
                "date": row["date"], "setting": row["setting"], "source": row["source"],
                "observed": value, "observed_se": None, "hajduch": h, "standard": s,
                "hajduch_minus_observed": h - value, "standard_minus_observed": s - value,
                "hajduch_minus_standard": h - s,
            })
    report["comparison"]["scale_sensitivity"] = sensitivity
    report["sobral_4inch_refit"] = {
        "table_ii_micrometer_readings": eclipse.sobral_refit(),
        "tables_iii_to_vi_normal_totals": eclipse.sobral_refit(published_totals=True),
    }
    for refit in report["sobral_4inch_refit"].values():
        refit["hajduch_minus_refit_arcsec"] = h - refit["limb_arcsec"]
        refit["standard_minus_refit_arcsec"] = s - refit["limb_arcsec"]
        refit["hajduch_minus_standard_arcsec"] = h - s
    from foundations.local_dynamics.contact_clock.measurements import eclipse as contact_eclipse
    report["contact_exchange"] = contact_eclipse(report["comparison"]["points"])
    return report


def star_report(gamma=None):
    if gamma is None:
        _, gamma = field_ppn()
    stars = eclipse.read_table("bruns_2017_stars.csv")
    methods = {"MaxIm DL": "maxim_dl_arcsec", "Astrometrica": "astrometrica_arcsec"}
    reductions = [(method, row) for method in methods for row in stars]
    readings = [
        Reading(f"{method}, star {r['star']}", float(r[methods[method]])) for method, r in reductions
    ]
    half_limb = eclipse.ppn_limb(0)
    half_bending = [eclipse.shift_arcsec(half_limb, r["impact_solar_radii"]) for r in stars]

    def score(limb):
        predicted = [eclipse.shift_arcsec(limb, r["impact_solar_radii"]) for r in stars]
        metrics = {}
        passes = []
        for column in methods.values():
            observed = [float(r[column]) for r in stars]
            flat = mean(observed)
            error = rms([p - y for p, y in zip(predicted, observed, strict=True)])
            half_error = rms([p - y for p, y in zip(half_bending, observed, strict=True)])
            flat_error = rms([flat - y for y in observed])
            name = column.removesuffix("_arcsec")
            metrics[f"{name}_rms_arcsec"] = error
            metrics[f"{name}_half_bending_rms_arcsec"] = half_error
            metrics[f"{name}_constant_rms_arcsec"] = flat_error
            passes.append(error < min(half_error, flat_error))
        return Score(predicted * len(methods), all(passes), metrics)

    report = paired_report(
        "solar-eclipse-star-shifts", "https://arxiv.org/abs/1802.00343",
        "In each reduction of the same 20 stars, beat both half bending and its best constant shift in radial RMS.",
        "Leading Schwarzschild null-geodesic deflection", "arcsec", readings,
        score(eclipse.ppn_limb(gamma)), score(eclipse.schwarzschild_limb()),
        family="Solar gravitational optics",
    )
    for point, (method, row) in zip(report["comparison"]["points"], reductions, strict=True):
        point.update(
            star=int(row["star"]), reduction=method, impact_solar_radii=float(row["impact_solar_radii"])
        )
    from foundations.local_dynamics.contact_clock.measurements import eclipse as contact_eclipse
    report["contact_exchange"] = contact_eclipse(report["comparison"]["points"])
    return report
