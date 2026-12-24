"""Stationary contact rules compared with published readouts and the same controls."""

from fractions import Fraction as Q
from .study import inverse_power


def eclipse(points):
    from gravity.qs_vir_redshift.prediction import C, GM, RS
    from gravity.solar_deflection.eclipse import shift_arcsec

    # Each endpoint contributes one calibrated clock factor to the transit time.
    mass_length = GM / C**2
    result = []
    for p in points:
        impact = Q(str(p.get("impact_solar_radii", 1)))
        both = shift_arcsec(4 * mass_length / RS, impact)
        one = both / 2
        v, err = p["observed"], p["observed_se"]
        r = dict(
            setting=p["setting"],
            observed=v,
            observed_se=err,
            prediction=both,
            residual=both - v,
            minus_reference=both - p["standard"],
            one_end=one,
            one_end_residual=one - v,
        )
        if err:
            r.update(
                signed_error_units=(both - v) / err, one_end_error_units=(one - v) / err
            )
        result.append(r)
    return result


def mercury(observed, sigma):
    from gravity.orbits.mercury.orbit import P, UNITS

    result = dict(
        published_beta_minus_one=observed,
        quoted_sigma=sigma,
        reference_beta_minus_one=0.0,
    )
    # Table 3 gives the derived gravitoelectric term along the mean orbit plane.
    # This and the fitted beta use the same tracking, so they count as one case.
    result["fitted_advance_arcsec_century"] = 42.9799
    result["advance_standard_error"] = 0.0009
    result["source"] = "https://doi.org/10.3847/1538-3881/aa5be2"
    for rule in ("transfer", "two checks"):
        # The quadratic term of f^-4 - f^-2 sets the radial oscillation frequency.
        a = inverse_power(Q(0), rule, 4)[2]
        b = inverse_power(Q(0), rule, 2)[2]
        advance = (a - b) / 4
        anomaly = 3 - advance
        result[rule] = dict(
            beta_minus_one=float(anomaly),
            residual=float(anomaly) - observed,
            minus_reference=float(anomaly),
            signed_error_units=(float(anomaly) - observed) / sigma,
            advance_arcsec_century=float(UNITS * advance / P),
            advance_minus_fitted=float(UNITS * advance / P)
            - result["fitted_advance_arcsec_century"],
        )
    return result


def source_bound():
    # Extended, nonoverlapping material; split the integral of rho/r at 0.2 m.
    # G is bounded above here. The apparatus calculation uses the measured central G.
    G = Q("6.68e-11")
    mass, rho, d, split = 600, 23000, Q(".047"), Q(".2")
    u = G * (2 * Q(22, 7) * rho * split**2 + mass / split) / 299792458**2
    force_error = 2 * u * G * mass / d**2
    phase_error = 4 * 16200000 * Q(".16") ** 2 * force_error
    return dict(
        max_source_kg=mass,
        density_cap_kg_m3=rho,
        min_clearance_m=float(d),
        upper_moved_source_load=float(u),
        upper_nonlinear_phase_rad=float(phase_error),
    )


def tower(point, systematic):
    obs, se = point["observed"], point["observed_se"]
    return dict(
        predicted_gain=1.0,
        observed=obs,
        counting_sigma=se,
        systematic_limit=systematic,
        residual=1 - obs,
        minus_reference=1 - point["standard"],
    )


def tungsten(cloud, reference_nominal):
    return dict(
        nominal=cloud["nominal"],
        nominal_residual=cloud["nominal_residual"],
        nominal_minus_reference=cloud["nominal"] - reference_nominal,
        selected_cloud=cloud["cloud_phase"],
        selected_cloud_residual=cloud["cloud_residual"],
        same_cloud_reference=cloud["reference_cloud_phase"],
        cloud_minus_reference=cloud["cloud_minus_reference"],
        observed=cloud["measured"],
        stat_sigma=cloud["stat_sigma"],
        external_G_nominal_sigma=cloud["nominal_g_sigma"],
        apparatus_transfer=cloud["apparatus_transfer"],
        transfer_residual=cloud["transfer_residual"],
        combined_transfer_sigma=cloud["combined_sigma"],
        nominal_extended_source_bound=source_bound(),
    )


def observables():
    from simulator.evidence import mercury_perihelion, tungsten_phase
    from gravity.solar_deflection.records import limb_report, star_report
    from gravity.material_universality.exchange_clock.records import pound_snider
    from .shell_body import lunar_fall

    return dict(
        eclipses=limb_report()["contact_exchange"],
        star_positions=star_report()["contact_exchange"],
        mercury=mercury_perihelion()["contact_exchange"],
        lunar_fall=lunar_fall(),
        tower=pound_snider()["contact_exchange"],
        tungsten=tungsten_phase()["contact_exchange"],
    )


if __name__ == "__main__":
    import json

    print(json.dumps(observables(), indent=2))
