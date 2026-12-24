"""Finite stellar returns on the original J1539 gravity and J0651 survey protocols."""

from cmath import exp
from fractions import Fraction as F
from functools import cache
from math import fsum, log, log10, pi, sqrt

from simulator.comparison import Reading, Score, paired_report
from gravity.compact_binary.j0651.secondary import orbit as optical
from gravity.spherical_collapse.exterior.interval import I
from .... import hot_star as hot, impedance, material, survey_record
from .. import orbits, response

Q, R1, R2 = map(F, (".395", ".139", ".280"))
J0651 = material.eclipses
BROAD = ((0.26, 0.04), (0.50, 0.04), (0.0371, 0.0012), (0.0142, 0.0010))
BROWN = ((0.247, 0.015), (0.49, 0.02), *BROAD[2:])


def passive_power(beta):
    """Sharp bounds over normalized positive returns, including mixtures with zero net amplitude."""
    if not 0 <= beta <= 1:
        raise ValueError("The fraction sent into material must lie between zero and one.")
    return max(0, 1 - 2 * beta) ** 2, 1


def transfer(q, r1, r2, beta, model="rms", stars=("secondary", "secondary")):
    """q=M2/M1, radii in units of orbital separation, and time in units of 1/orbital angular frequency."""
    if min(q, r1, r2) <= 0 or not 0 <= beta <= 1 or len(stars) != 2:
        raise ValueError("Supply two positive stellar radii, a positive mass ratio and a passive share.")
    components = []
    for r, ratio, name, weight in zip((r1, r2), (q, 1 / q), stars, (q / (1 + q), 1 / (1 + q)), strict=True):
        angle = 2 * sqrt((1 + ratio) * r**3)  # 2 n sqrt(R³/Gm), from Kepler's equation
        if model == "kelvin":
            rms = 2 * pi * sqrt(5 / 4)
            signal = exp(-1j * angle * rms)
        else:
            _, periods, weights, rms = orbits.load(name)
            if model == "spectrum":
                signal = response.port(angle, periods, weights)
            elif model == "rms":
                signal = exp(-1j * angle * rms)
            else:
                raise ValueError("Unknown stellar return.")
        components.append((weight, signal, response.real_floor(angle, rms)))
    h = 1 - beta + beta * sum(w * s for w, s, _ in components)
    floor = max(0, 1 - beta + beta * fsum(w * z for w, _, z in components)) ** 2
    return {"power": abs(h) ** 2, "real": h.real, "imag": h.imag, "moment_floor": floor}


def compression(angles, fractions, beta):
    """Monotone amplitude-error bound for replacing the archived spectrum by its static time."""
    _, periods, weights, rms = orbits.load("secondary")
    mean_offset = abs(fsum(w * (t - rms) for w, t in zip(weights, periods, strict=True)))
    mean_square = fsum(w * (t - rms) ** 2 for w, t in zip(weights, periods, strict=True))
    per_star = []
    for angle in angles:
        chord = fsum(w * min(2.0, angle * abs(t - rms)) for w, t in zip(weights, periods, strict=True))
        taylor = angle * mean_offset + 0.5 * angle**2 * mean_square
        per_star.append(min(chord, taylor))
    delta = beta * fsum(f * e for f, e in zip(fractions, per_star, strict=True)) + 1e-12
    return dict(amplitude=delta, power=2 * delta)


def gravity_compression(qlo, qhi, r1hi, r2hi):
    beta = float(impedance.delayed_share(1, qlo))
    angles = 2 * sqrt((1 + qhi) * r1hi**3), 2 * sqrt((1 + 1 / qlo) * r2hi**3)
    certificate = compression(angles, (qhi / (1 + qhi), 1 / (1 + qlo)), beta)
    certificate["log_g"] = 2 * certificate["amplitude"] / (5 * log(10) * (1 - 2 * beta))
    return certificate


def gravity_box(qlo, qhi, rlo, rhi):
    # For q<1 the minimum power increases with q. Both the prompt shape factor
    # and r^10 also increase, so these endpoints cover the full marginal box.
    if not 0 < qlo <= qhi <= 1 or not 0 < rlo <= rhi:
        raise ValueError("Use the published secondary-to-primary mass convention.")
    lo, _ = passive_power(impedance.delayed_share(1, qlo))
    coefficient = I(qlo * (1 + qlo) ** 3 * rlo**10 * lo, qhi * (1 + qhi) ** 3 * rhi**10)
    period = I(hot.P - 2 * hot.DP, hot.P + 2 * hot.DP)
    loss = I(hot.LOSS - 2 * hot.DLOSS - hot.EXTERNAL, hot.LOSS + 2 * hot.DLOSS + hot.EXTERNAL) * I(
        F(9, 10), 1
    )
    return [log10(v) for v in hot.required_gravity(coefficient, period, loss)]


def point_gravity(power, tidal=0):
    return log10(
        hot.gravity_from_decay(float(hot.P), float(Q), float(R1), -float(hot.LOSS) * (1 - tidal), power)
    )


def replay(case, old, score):
    points = old["comparison"]["points"]
    readings = [Reading(p["setting"], p["observed"], p["observed_se"]) for p in points]
    ref = old["standard"]
    standard = Score([p["standard"] for p in points], ref["status"] == "PASS", ref["metrics"])
    return paired_report(
        case,
        old["source"],
        old["criterion"],
        ref["theory"],
        old["comparison"]["unit"],
        readings,
        score,
        standard,
        family=ref["family"],
    )


@cache
def gravity():
    old = hot.gravity_report()
    beta = impedance.delayed_share(1, Q)
    powers = {}
    for law, b in (("half", 0.5), ("quarter", 0.25), ("junction", float(beta))):
        for model in ("kelvin", "spectrum", "rms"):
            tr = transfer(float(Q), float(R1), float(R2), b, model)
            powers[law + "_" + model] = {**tr, "log_g": point_gravity(tr["power"])}
    central = powers["junction_rms"]["log_g"]
    all_returns = gravity_box(Q, Q, R1, R1)
    outer = gravity_box(F(".333"), F(".481"), F(".133"), F(".145"))
    observed = [old["standard"]["metrics"][s] for s in ("observed_low", "observed_high")]
    score = hot.binary.band_score(central, outer, observed)
    assert observed[0] <= all_returns[0] <= central <= all_returns[1] <= observed[1]
    result = replay("j1539-junction-surface-gravity", old, score)
    hot_radius = 0.142
    quarter = transfer(float(Q), hot_radius, float(R2), 0.25)
    log_g = log10(
        hot.gravity_from_decay(float(hot.P), float(Q), hot_radius, -float(hot.LOSS), quarter["power"])
    )
    result.update(
        shape=old["shape"],
        external_allowance_fs=old["external_allowance_fs"],
        timing={
            "period_s": float(hot.P),
            "period_se_s": float(hot.DP),
            "loss": float(hot.LOSS),
            "loss_se": float(hot.DLOSS),
            "tidal_fraction": [0.0, 0.1],
        },
        initial_timing={k: old["old_timing"][k] for k in ("period_s", "decay", "sd", "reference")},
        central_delayed_share=float(beta),
        central_passive_power=list(map(float, passive_power(beta))),
        central_all_returns_log_g=all_returns,
        central_comparisons=powers,
        gravity_input_box={"q": [0.333, 0.481], "r1": [0.133, 0.145], "r2": [0.272, 0.288]},
        quarter_shape_example=dict(
            q=float(Q),
            r1=hot_radius,
            r2=float(R2),
            share=0.25,
            tidal_fraction=0,
            power=quarter["power"],
            log_g=log_g,
        ),
        compression_bound=gravity_compression(float(Q), float(Q), float(R1), float(R2)),
        shape_box_compression_bound=gravity_compression(0.333, 0.481, 0.145, 0.288),
        max_share_guaranteeing_in_band_at_nominal_loss=(1 - 10 ** (2.5 * (point_gravity(1) - observed[1])))
        / 2,
        sources=old["sources"][:2],
    )
    return result


def survey_point(period, masses, radii, spin, beta, model, stars=("secondary", "secondary")):
    m1, m2 = masses
    axis = (material.SOLAR_TIME * (m1 + m2) * (period / (2 * pi)) ** 2) ** (1 / 3) / material.SOLAR_RADIUS
    tr = transfer(m2 / m1, radii[0] / axis, radii[1] / axis, beta, model, stars)
    rate = 1e12 * J0651.material_decay(period, m1, m2, *radii, spin)
    return dict(
        masses=list(masses),
        radii=list(radii),
        spin=spin,
        share=beta,
        reference=rate,
        rate=rate * tr["power"],
        all_spectra_rate=[rate, rate * tr["moment_floor"]],
        **tr
    )


def survey_enclosure(period, calibration, ref_band, share):
    """Enclose both optical errors on each input and any positive spectrum with this static response."""
    (a, b), (c, d), (r, s), (t, u) = [(v - 2 * e, v + 2 * e) for v, e in calibration]
    largest_times = [orbits.load("secondary")[3] * orbits.dynamical(m, R) for m, R in ((a, s), (c, u))]
    weights = (d / (a + d), b / (b + c))
    re = 1 - share * fsum(
        w * (1 - response.real_floor(4 * pi / period, z)) for w, z in zip(weights, largest_times)
    )
    return [ref_band[0], ref_band[1] * max(0, re - 1e-12) ** 2]


def survey_compression(period, masses, radii, largest_rate):
    (a, b), (c, d) = masses
    angles = [4 * pi / period * orbits.dynamical(m, r) for m, r in zip((a, c), radii, strict=True)]
    cert = compression(angles, (d / (a + d), b / (b + c)), 0.25)
    return {**cert, "rate_bound": largest_rate * cert["power"]}


def secondary_velocity_test():
    """Conditional J0651 velocity forecast with the same static time and spin inertia in both stars."""
    inertia, _, _, rms = orbits.load("secondary")
    star = orbits.old.Response(inertia, (2 * pi / rms) ** 2)
    stars = (star, star)
    forecast = optical.forecast(stars=stars)
    keys = (
        "k1_kms",
        "inclination_deg",
        "fractional_radii",
        "observed_band_1e12",
        "velocity_windows_kms",
        "velocity_domain_kms",
        "minimum_log_rate_slope_per_kms",
    )
    result = {k: forecast[k] for k in keys}
    k1, inc = result["k1_kms"], result["inclination_deg"]
    radii = result["fractional_radii"]
    linked = orbits.old.prior.optical_orbit(forecast["period_s"], 0.262, 1)
    m1, m2 = linked["masses"]
    k2 = k1 * m1 / m2
    rate = optical.optical_decay(k1, k2, inc, *radii, 1, stars=stars)
    result["linked_forward"] = dict(
        k2_kms=k2, rate=1e12 * rate["candidate"], reference=1e12 * rate["reference"]
    )
    result["optical_corner_controls"] = []
    for speed in (606.9, 626.9):
        for inclination in (79.8, 89.0):
            corner = dict(k1_kms=speed, inclination_deg=inclination)
            for law in ("candidate", "reference"):

                def residual(k):
                    fastest = optical.optical_decay(speed, k, inclination, *radii, 1, stars=stars)[law]
                    return 1e12 * fastest - result["observed_band_1e12"][1]

                corner[law] = orbits.old.crossing(residual, 230, 510)
            result["optical_corner_controls"].append(corner)
    return result


@cache
def survey():
    old = survey_record.report()
    _, _, period, journal, _ = J0651.reduction("journal")
    ref = old["standard"]["metrics"]
    measured = [ref["observed_low"], ref["observed_high"]]
    radii = [J0651.R1, J0651.R2]
    central_mass = (J0651.M1, J0651.M2)
    central = survey_point(period, central_mass, radii, 0, 0.25, "rms")
    all_spectra = survey_enclosure(period, BROAD, [ref["forecast_low"], ref["forecast_high"]], 0.25)
    time_scale = orbits.load("secondary")[3] / (2 * pi * sqrt(5 / 4))

    def compact_enclosure(inputs):
        bounds = material.profile_ranges(period, 2, 12, 0.25, masses=inputs[:2], time_scale=time_scale)
        return [bounds[0] * 1e12 - 1e-10, bounds[1] * 1e12 + 1e-10]

    outer = compact_enclosure(BROAD)

    def inside(rate):
        return measured[0] <= rate <= measured[1]

    tracks = {}
    for name, cal in (("original", BROAD), ("brown", BROWN)):
        tracks[name] = [
            dict(
                marginal_errors=k,
                **survey_point(period, [v + k * e for v, e in cal[:2]], radii, 0, 0.25, "rms")
            )
            for k in (0, 0.5, 1, 1.5, 2)
        ]
    previous = old["prompt_witness"]
    prior_witness = survey_point(period, [previous["m1"], previous["m2"]], radii, 0, 0.25, "rms")
    choices = [prior_witness, *tracks["original"]]
    witness = next((v for v in choices if inside(v["rate"])), None)
    score = hot.binary.band_score(central["rate"], outer, measured)
    # A range that merely touches the observation does not establish that a state realizes it.
    result = replay(
        "j0651-quarter-stellar-clock", old, Score(score.predictions, witness is not None, score.metrics)
    )
    examples = {}
    for name, b in (
        ("half", 0.5),
        ("quarter", 0.25),
        ("junction", float(impedance.delayed_share(*central_mass))),
    ):
        for model in ("kelvin", "spectrum", "rms"):
            examples[name + "_" + model] = survey_point(period, central_mass, radii, 0, b, model)
    thermal = survey_point(period, central_mass, radii, 0, 0.25, "spectrum", orbits.ECLIPSE)
    # Keep the older prompt example and the independently linked optical geometry in the comparison.
    # These are controls for the same mass-junction rule used for J1539.
    linked = orbits.old.prior.optical_orbit(period, 0.262, 1)
    inherited = [previous["m1"], previous["m2"]]
    brown_junction = {}
    for label, masses, rr, spin in (
        ("inherited_zero_spin", inherited, radii, 0),
        ("inherited_synchronous", inherited, radii, 1),
        ("linked_one_error", linked["masses"], linked["radii"], 1),
    ):
        beta = float(impedance.delayed_share(*masses))
        example = survey_point(period, masses, rr, spin, beta, "rms")
        brown_junction[label] = example
    sync = brown_junction["inherited_synchronous"]
    brown_junction["synchronous_all_returns"] = [
        sync["reference"],
        sync["reference"] * passive_power(sync["share"])[0],
    ]
    linked_example = brown_junction["linked_one_error"]
    ki = orbits.load("secondary")[0]
    spin_radius = [r * sqrt(ki / 0.2) for r in linked["radii"]]
    profile_prompt = 1e12 * J0651.material_decay(period, *linked["masses"], *spin_radius, 1)
    brown_junction["linked_with_profile_inertia"] = {
        "inertia": ki,
        "rate": profile_prompt * linked_example["power"],
        "reference": profile_prompt,
        "all_spectra_rate": [profile_prompt, profile_prompt * linked_example["moment_floor"]],
    }
    compression_bounds = {}
    for label, point in (("nominal", central), ("witness", witness)):
        if point is None:
            continue
        cert = survey_compression(period, [(m, m) for m in point["masses"]], radii, abs(point["reference"]))
        spectrum = survey_point(period, point["masses"], radii, point["spin"], 0.25, "spectrum")
        cert["absolute_change"] = abs(point["rate"] - spectrum["rate"])
        compression_bounds[label] = cert
    for label, inputs in (("original_box", BROAD), ("brown_box", BROWN)):
        masses = [(m - 2 * e, m + 2 * e) for m, e in inputs[:2]]
        max_radii = [r + 2 * e for r, e in inputs[2:]]
        # Both stellar boxes are contained in the original broad box.
        compression_bounds[label] = survey_compression(period, masses, max_radii, abs(ref["forecast_low"]))
    measures = {
        k: old[k]
        for k in (
            "raw_count",
            "usable",
            "nights",
            "bootstrap",
            "sensitivity_shift",
            "nearby_alias_delta_square",
            "sources",
        )
    }
    result.update(
        **measures,
        frozen_delayed_fraction=0.25,
        nominal=central,
        stellar_examples=tracks,
        prior_prompt_witness=prior_witness,
        attainable_rate_in_survey_band=witness is not None,
        witness=witness,
        witness_in_original_optical_box=witness is not None
        and all(
            abs(x - v) <= 2 * e + 1e-15
            for x, (v, e) in zip((*witness["masses"], *witness["radii"]), BROAD, strict=True)
        ),
        original_optical_calibration=[list(v) for v in BROAD],
        spin_range=[0, 1],
        all_positive_spectra_enclosure=all_spectra,
        brown_compressed_enclosure=compact_enclosure(BROWN),
        rms_over_kelvin_time=time_scale,
        compression_bounds=compression_bounds,
        brown_optical_calibration=[list(v) for v in BROWN],
        brown_mass_junction=brown_junction,
        central_comparisons=examples,
        evolved_helium_primary_control=thermal,
        eleven_eclipse_joint_chi2=J0651.evaluate(journal, central["rate"] * 1e-12, 0)["joint_square"],
        eight_figure_joint_chi2=J0651.evaluate(
            J0651.extended_calibration(period)[1], central["rate"] * 1e-12, 0
        )["joint_square"]
    )
    return result
