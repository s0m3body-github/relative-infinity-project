"""Paired predictions on the same measured records, calibrations, and criteria."""

import csv
import itertools
from fractions import Fraction as Q
from math import acos, exp, pi, sin, sqrt
from pathlib import Path
from statistics import mean, stdev

from gravity.quantum_exchange import bridge
from gravity.orbits.mercury import orbit as mercury
from gravity.quantum_exchange.hydrogen_source import atom, records as hydrogen_records
from gravity.quantum_exchange.triangle import registers
from foundations.finite_math.matrix_membrane import spectrum as open_spectrum
from foundations.local_dynamics.motion_phase import coupling as caesium
from foundations.local_dynamics.motion_phase import fountain, waveguide
from foundations.local_dynamics.motion_phase.chip import closure as chip, populations
from foundations.local_dynamics.motion_phase.doubling.fixture import close_pairs
from foundations.local_dynamics.motion_phase.polarization import (
    closure,
    meridian,
    return_check,
    selection,
)
from quantum.electromagnetism.two_photon import ions, magnetic, polarization

from . import energy_path, protocols, standard
from .comparison import Reading, Score, paired_report, rms, rows
from .examples import CAVITY_SOURCE, photon_yield, raised_clock
from .lab.providers import routes
from .local import pi_interval, rotation

HERE = Path(__file__).resolve().parent
STUDIES = HERE.parent / "quantum/energy_exchange"


def swap_revival(quadratures=None):
    if quadratures is None:
        quadratures = energy_path.dimer_quadratures
    archive = rows(STUDIES / "phase_current/results/swap_scores.csv")
    (calibration,) = (
        r for r in archive if r["split"] == "interleaved" and r["k"] == "0"
    )
    phase_cycles = Q(calibration["phase_rad"]) / sum(pi_interval(46))
    rate = Q(calibration["fit_MHz"]) / 1000
    observed = {}
    readings = []
    for r in rows(STUDIES / "detuning/data/swap_counts.csv"):
        t = int(r["duration_ns"])
        if abs(Q(r["setting"]) - Q("0.47")) < Q("0.000001") and (t - 12) % 16 == 0:
            blocks = [int(r[f"block{i}_of_200"]) for i in range(6, 11)]
            observed[t] = sum(blocks) / 1000
            readings.append(
                Reading(
                    f"{t} ns", observed[t], stdev(blocks) / (200 * sqrt(len(blocks)))
                )
            )
    if len(observed) != 25:
        raise ValueError("Expected 25 held-out swap durations")
    floor = min(observed[76] - observed[28], observed[76] - observed[108]) / 2
    (sharing_cost,) = (
        float(r["test_rms"])
        for r in archive
        if r["split"] == "interleaved" and r["k"] == "1"
    )

    def score(signal):
        preds = []
        for t in observed:
            preds.append(
                float(calibration["offset"])
                + float(calibration["drift_per_us"]) * t / 1000
                + float(calibration["amplitude"]) * exp(-t / 1500) * signal(t)
            )
        errors = [p - y for p, y in zip(preds, observed.values(), strict=True)]
        worst = max(map(abs, errors))
        return Score(
            preds,
            worst < floor and rms(errors) < sharing_cost,
            {
                "held_out_durations": len(errors),
                "rmse_fraction": rms(errors),
                "maximum_error": worst,
                "monotone_error_floor": floor,
                "sharing_cost_rmse_fraction": sharing_cost,
            },
        )

    # The fitted phase belongs to the detector. The physical preparation
    # is localized and the delivered hopping J/h is half the doublet gap.
    c, s = rotation(phase_cycles, 44)

    def finite_signal(t):
        population, coherence = quadratures(rate / 2, t)
        return float(c * population - s * coherence)

    return paired_report(
        "swap-revival",
        CAVITY_SOURCE,
        "Beat the monotone maximum-error floor and the archived equal-sharing-cost RMS.",
        "Resonant Jaynes–Cummings exchange",
        "excited fraction",
        readings,
        score(finite_signal),
        score(
            lambda t: 2 * float(standard.swap_population(rate * t + phase_cycles)) - 1
        ),
        family="Circuit QED",
    )


def simulated_fringe_mhz(detuning):
    # Differences between four simulated samples (1 ns apart) give the sinusoid
    # frequency on the (0,500) MHz branch.
    p = [protocols.ramsey_receiver(detuning * i / 1000) for i in range(4)]
    d0, d1, d2 = [b - a for a, b in itertools.pairwise(p)]
    if abs(d1) < Q(1, 10**8):
        return None
    cosine = float((d0 + d2) / (2 * d1))
    if abs(cosine) > 1:
        return None
    return 1000 * acos(cosine) / (2 * pi)


def transferred_phase():
    records = rows(STUDIES / "phase_current/data/ramsey_frequencies.csv")
    obs = [float(r["observed_MHz"]) for r in records]
    if len(obs) != 14:
        raise ValueError("Expected the 14 published frequency markers")
    baseline = rms(y - obs[0] for y in obs[1:])

    def score(fringe):
        preds = [fringe(Q(r["detuning_MHz"])) for r in records]
        metrics = {"frequencies": len(obs), "constant_holdout_rms_MHz": baseline}
        if None in preds:
            return Score(preds, False, metrics)
        errors = [p - y for p, y in zip(preds, obs, strict=True)]
        slip = max(map(abs, errors)) * 120 / 1000
        metrics.update(
            max_cycle_error_over_120_ns=slip,
            rms_MHz=rms(errors),
            held_out_rms_MHz=rms(errors[1:]),
            mean_prediction_minus_measured_MHz=mean(errors),
        )
        return Score(preds, rms(errors[1:]) < baseline and slip < 0.5, metrics)

    return paired_report(
        "transferred-phase",
        "https://doi.org/10.1038/nature06124",
        "Resolve fringes, beat the first-marker constant, and stay within half a cycle over 120 ns.",
        "Coherent Ramsey transport",
        "MHz",
        [
            Reading(r["detuning_MHz"] + " MHz detuning", y)
            for r, y in zip(records, obs, strict=True)
        ],
        score(simulated_fringe_mhz),
        score(standard.fringe_mhz),
        family="Circuit QED",
    )


def photon_number_timing():
    records = rows(STUDIES / "detuning/data/swap_times.csv")
    ns = [int(r["photons"]) for r in records]
    if ns != list(range(1, 16)):
        raise ValueError(
            "Expected the calibration and all 14 higher-number optima from Fig. S2"
        )
    first_ns = Q(records[0]["optimal_pulse_ns"])
    measured = [float(r["optimal_pulse_ns"]) for r in records[1:]]
    occupations = ns[1:]
    flat_errors = [float(first_ns) - t for t in measured]
    linear_errors = [
        float(first_ns / n) - t for n, t in zip(occupations, measured, strict=True)
    ]

    def score(duration):
        predicted = [float(duration(first_ns, n)) for n in occupations]
        errors = [p - y for p, y in zip(predicted, measured, strict=True)]
        passed = all(
            abs(e) < min(abs(flat), abs(linear))
            for e, flat, linear in zip(errors, flat_errors, linear_errors, strict=True)
        )
        return Score(
            predicted,
            passed,
            {
                "calibration_ns": float(first_ns),
                "held_out_occupations": len(errors),
                "rms_ns": rms(errors),
                "max_abs_error_ns": max(map(abs, errors)),
                "flat_rms_ns": rms(flat_errors),
                "linear_rate_rms_ns": rms(linear_errors),
            },
        )

    return paired_report(
        "photon-number-timing",
        "https://doi.org/10.1038/nature08005",
        "At each higher occupation, beat both a constant swap duration and a rate proportional to occupation.",
        "Resonant Jaynes–Cummings ladder",
        "ns",
        [Reading(f"n={n}", t) for n, t in zip(occupations, measured, strict=True)],
        score(protocols.first_swap_duration),
        score(standard.first_swap_duration),
        family="Circuit QED",
    )


def neutron_spectrum(year):
    case, source, expected = {
        "2012": ("neutron-rabi-2012", "https://arxiv.org/pdf/1512.09134", 2),
        "2018": (
            "neutron-spectrum-2018",
            "https://doi.org/10.34726/hss.2024.105683",
            5,
        ),
        "2021": ("neutron-ramsey-2021", "https://arxiv.org/pdf/2301.08583", 1),
    }[year]
    g, cells = (bridge.CORNER_CUBE_G, 128) if year == "2021" else (bridge.PF2_G, 64)
    records = [
        r
        for r in rows(HERE.parent / "gravity/quantum_exchange/measurements.csv")
        if r["campaign"] == year
    ]
    if len(records) != expected:
        raise ValueError(f"Incomplete {year} neutron measurement set")
    observations = [
        Reading(
            f"{r['method']} {r['lower']}→{r['upper']}",
            float(r["frequency_Hz"]),
            float(r["quoted_sigma_Hz"]),
        )
        for r in records
    ]

    def score(predict):
        predictions = [
            float(predict(int(r["lower"]), int(r["upper"]))) for r in records
        ]
        worst = max(
            abs(p - o.value) / o.standard_error
            for p, o in zip(predictions, observations, strict=True)
        )
        return Score(predictions, worst <= 2, {"max_abs_quoted_sigma": worst})

    return paired_report(
        case,
        source,
        "Each fitted transition center lies within two quoted uncertainties. Shared-fit rows are correlated.",
        "Schrödinger quantum bouncer in uniform Newtonian gravity",
        "Hz",
        observations,
        score(lambda i, j: bridge.transition_hz(i, j, g, cells)),
        score(
            lambda i, j: standard.neutron_transition_hz(
                i, j, g, bridge.NEUTRON_KG, bridge.H
            )
        ),
        family="QM + Newtonian gravity",
    )


def capture_mass_energy():
    # The paper publishes the pooled 1 - Δm*c²/E. Express the same result as a ratio.
    ratio, sigma = 1.00000014, 0.00000044

    def score(prediction):
        z = (float(prediction) - ratio) / sigma
        return Score([float(prediction)], abs(z) <= 2, {"residual_in_quoted_sigma": z})

    return paired_report(
        "capture-mass-energy",
        "https://doi.org/10.1038/4381096a",
        "The pooled inertial mass-energy ratio lies within two published uncertainties.",
        "Special-relativistic rest mass and photon spectroscopy",
        "Δm c² / E",
        [Reading("Si and S combined", ratio, sigma)],
        score(bridge.C**2 * bridge.inertial_mass(1)),
        score(1),
        family="SR",
    )


def tungsten_phase():
    from gravity.tungsten_phase import action, analyse, newtonian

    def score(prediction):
        residual = prediction - analyse.MEASURED
        return Score(
            [prediction],
            abs(residual) <= 2 * analyse.STAT_ERROR,
            {
                "residual_microrad": residual * 1e6,
                "residual_in_statistical_errors": residual / analyse.STAT_ERROR,
            },
        )

    result = paired_report(
        "tungsten-source-phase",
        "https://doi.org/10.1038/nature13433",
        "Nominal geometry and ideal cloud centers reproduce the measured modulation within two reported statistical errors. This diagnoses apparatus reconstruction.",
        "Newtonian source field and three-pulse atom interferometry",
        "rad",
        [
            Reading(
                "(lower−upper) close minus far, recoil-reversed",
                analyse.MEASURED,
                analyse.STAT_ERROR,
            )
        ],
        score(action.phase()),
        score(newtonian.phase()),
        family="Atom optics + Newtonian gravity",
    )
    from gravity.tungsten_phase.cloud_shape import report as cloud_report

    from foundations.local_dynamics.contact_clock.measurements import tungsten as contact_tungsten

    cloud = cloud_report()
    result["selected_cloud_sensitivity_same_observation"] = cloud
    result["contact_exchange"] = contact_tungsten(cloud, result["comparison"]["points"][0]["standard"])
    return result


def drive_field_energy():
    from quantum.energy_exchange.drive_energy import finite, reference

    records = rows(STUDIES / "drive_energy/measurements.csv")
    labels = ("all", "g", "e")
    observations = [
        Reading(f"{row['angle_pi']}π {label}", float(row[label]))
        for row in records
        for label in labels
    ]

    def score(predict):
        values = [x for row in records for x in predict(float(row["angle_pi"]))]
        residuals = [v - r.value for r, v in zip(observations, values, strict=True)]
        metrics = {
            f"{label}_rmse_photons": rms(residuals[i::3])
            for i, label in enumerate(labels)
        }
        return Score(values, max(metrics.values()) <= 1, metrics)

    return paired_report(
        "drive-field-energy",
        "https://arxiv.org/pdf/2109.09648",
        "Fig. 3b, RMS error at most one photon on each of the all, g and e curves. Engineering threshold.",
        "Circuit QED, driven Lindblad equation and measured-line photon flux",
        "photons",
        observations,
        score(finite.predict),
        score(reference.predict),
        family="Circuit QED",
    )


def drive_power_traces():
    from quantum.energy_exchange.drive_energy.traces import analyse

    records = [r for r in analyse.rows() if r["split"] == "holdout"]
    per_angle = analyse.grouped(records, ("angle_pi", "observable"))

    def score(key):
        metrics = {
            observable
            + "_worst_angle_rmse": max(
                r[key] for r in per_angle if r["observable"] == observable
            )
            for observable in ("all", "e_minus_g")
        }
        return Score(
            [r[key] for r in records], max(metrics.values()) <= analyse.TARGET, metrics
        )

    return paired_report(
        "drive-power-traces",
        "https://arxiv.org/pdf/2109.09648",
        "Figs. 2 and S1, held-out RMS at most 0.0025 photons/ns for each rotation and observable.",
        "Circuit QED, forward master equation and adjoint readout effect",
        "photons/ns",
        [
            Reading(
                f"{r['angle_pi']}π {r['time_ns']} ns {r['observable']}", r["observed"]
            )
            for r in records
        ],
        score("finite_nominal"),
        score("standard_nominal"),
        family="Circuit QED",
    )


def triangle_circulation(readout=None):
    if readout is None:
        readout = registers.readout
    data = rows(HERE.parent / "gravity/quantum_exchange/triangle/figure2.csv")
    settings = [(int(r["time_ns"]), int(r["phase"])) for r in data]
    if (
        set(settings) != {(t, s) for t in (100, 200) for s in (-1, 0, 1)}
        or len(data) != 6
    ):
        raise ValueError("Require both elapsed times at each reported phase")
    observed = [float(r["contrast"]) for r in data]
    readings = [
        Reading(f"{t} ns, phase {s} × π/2", v)
        for (t, s), v in zip(settings, observed, strict=True)
    ]
    means = {
        t: mean(v for (time, _), v in zip(settings, observed, strict=True) if time == t)
        for t in (100, 200)
    }
    floor = rms([means[t] - v for (t, _), v in zip(settings, observed, strict=True)])

    def score(pred):
        errors = [p - v for p, v in zip(pred, observed, strict=True)]
        signed = sum(
            p * v > 0
            for (_, s), p, v in zip(settings, pred, observed, strict=True)
            if s
        )
        return Score(
            pred,
            signed == 4 and rms(errors) < floor,
            {
                "directions_correct": signed,
                "rms_contrast": rms(errors),
                "phase_blind_min_rms": floor,
                "max_abs_contrast_error": max(map(abs, errors)),
            },
        )

    finite = [readout(t, s) for t, s in settings]
    h = score([float(v) for v, _ in finite])
    h.metrics["max_numeric_error_bound"] = float(max(bound for _, bound in finite))
    return paired_report(
        "triangle-circulation",
        "https://doi.org/10.1038/nphys3930",
        "Reproduce all four nonzero-flux directions and beat the least RMS error possible for a phase-blind contrast at each time.",
        "Three-site rotating-wave hopping",
        "P(Q3) − P(Q2)",
        readings,
        h,
        score([standard.triangle_contrast(t, s) for t, s in settings]),
        family="Circuit QED",
    )


def hydrogen_radiative_lifetimes():
    data = hydrogen_records.read_lifetimes()
    readings = [Reading(r.setting, float(r.observed), float(r.error)) for r in data]

    def score(form):
        values = [atom.lifetime_ns(r.level, form) for r in data]
        pulls = [
            abs(value - r.observed) / r.error
            for value, r in zip(values, data, strict=True)
        ]
        within = sum(pull <= 2 for pull in pulls)
        return Score(
            list(map(float, values)),
            within == len(pulls),
            {
                "within_two_quoted_errors": within,
                "max_abs_quoted_errors": float(max(pulls)),
            },
        )

    report = paired_report(
        "hydrogen-radiative-lifetimes",
        "Four beam-foil hydrogen studies. Each point identifies its publication.",
        "Every state lifetime within two of its published uncertainties, scored per campaign.",
        "Coulomb hydrogen, electric dipole in the length form",
        "ns",
        readings,
        score("current"),
        score("length"),
        family="Atomic electrodynamics",
    )
    for point, row in zip(report["comparison"]["points"], data, strict=True):
        point["source"] = "https://doi.org/" + row.doi
    return report


def hydrogenic_2s(observable, current=False):
    heavy = observable in ("lifetime_ps", "magnetic_fraction")
    filename = "heavy_ions.csv" if heavy else "ion_measurements.csv"
    data = [
        r
        for r in rows(
            HERE.parent / "quantum/electromagnetism/two_photon" / filename
        )
        if r["observable"] == observable
    ]
    rate = observable == "rate_s"
    observed = [
        Reading(r["ion"], float(r["observed"]), float(r["quoted"])) for r in data
    ]
    predicted, bounds = [], []
    for row in data:
        z = int(row["Z"])
        if current:
            lo, hi = magnetic.observable(z, observable)
        else:
            lo, hi = ions.rate_bounds(z)
            if not rate:
                lo, hi = 10**9 / hi, 10**9 / lo
        predicted.append(float((lo + hi) / 2))
        bounds.append((float(lo), float(hi)))

    def score(values, intervals):
        pulls = [
            max(abs(lo - r.value), abs(hi - r.value)) / r.standard_error
            for (lo, hi), r in zip(intervals, observed, strict=True)
        ]
        return Score(
            values,
            max(pulls) <= 2,
            {
                "max_abs_quoted_errors": max(pulls),
                "within_two_quoted_errors": sum(p <= 2 for p in pulls),
            },
        )

    references = [float(r["standard"]) for r in data]
    case = "hydrogenic-2s-helium-rate" if rate else "hydrogenic-2s-ion-lifetimes"
    if current:
        case = {
            "rate_s": "hydrogenic-current-helium-rate",
            "lifetime_ns": "hydrogenic-current-ion-lifetimes",
            "lifetime_ps": "hydrogenic-current-heavy-lifetimes",
            "magnetic_fraction": "krypton-magnetic-branch",
        }[observable]
    result = paired_report(
        case,
        "Published metastable-level measurements and calculated references identified per ion.",
        "Every metastable 2s result within twice its quoted experimental error in its reported units.",
        "Published Coulomb and atomic-radiation calculations specified per ion",
        {"rate_s": "s⁻¹", "lifetime_ns": "ns", "lifetime_ps": "ps", "magnetic_fraction": "fraction"}[observable],
        observed,
        score(predicted, bounds),
        score(references, list(zip(references, references))),
        family="Atomic electrodynamics",
    )
    for p, row, bound in zip(result["comparison"]["points"], data, bounds, strict=True):
        p["source"] = "https://doi.org/" + row["measurement_doi"]
        p["standard_source"] = row["reference_source"]
        p["hajduch_numeric_bounds"] = list(bound)
        if current:
            pair, m1 = magnetic.channels(int(row["Z"]))
            p["electric_pair_per_s"] = float(sum(pair) / 2)
            p["magnetic_photon_per_s"] = float(sum(m1) / 2)
    return result


def deuterium_pair_polarization():
    controls, scans = polarization.runs()
    brightness, variance = polarization.weighted_mean(controls)
    flat, _ = polarization.weighted_mean(scans)
    readings = [
        Reading(f"run {r.run}, {float(r.angle):g}°", float(r.rate), float(r.error))
        for r in scans
    ]

    def statistic(values):
        return mean(
            ((p - r.value) / r.standard_error) ** 2
            for p, r in zip(values, readings, strict=True)
        )

    flat_stat = statistic([float(flat)] * len(scans))

    def score(probability):
        def predicted_with(open_rate, optics):
            by_angle = {
                angle: float(probability(angle, optics))
                for angle in {r.angle for r in scans}
            }
            return [float(open_rate) * by_angle[r.angle] for r in scans]

        t, leak, aperture = polarization.OPTICS
        dt, dl = polarization.TRANSMISSION_ERRORS
        values = predicted_with(brightness, polarization.OPTICS)
        loss = statistic(values)
        corners = [
            statistic(
                predicted_with(
                    float(brightness) + a * sqrt(variance),
                    (t + b * dt, leak + c * dl, aperture),
                )
            )
            for a, b, c in itertools.product((-1, 1), repeat=3)
        ]
        half_contrast = statistic(predicted_with(brightness, (t, leak, aperture / 2)))
        return Score(
            values,
            loss <= 2 and loss < flat_stat,
            {
                "mean_squared_pull": loss,
                "mean_squared_pull_flat": flat_stat,
                "open_rate_per_hour": float(brightness),
                "open_rate_se": sqrt(variance),
                "min_shared_calibration_corner_pull": min(corners),
                "max_shared_calibration_corner_pull": max(corners),
                "half_contrast_mean_squared_pull": half_contrast,
            },
        )

    return paired_report(
        "deuterium-pair-polarization",
        "https://storre.stir.ac.uk/bitstream/1893/32373/1/Perrie-thesis.pdf",
        "All polarizer runs, mean squared statistical pull at most 2 and below the best constant. Central optics and separate open-arm calibration.",
        "Quantum optics with finite aperture and measured polarizer transmissions, Perrie Eq. 4.6",
        "normalized coincidences/hour",
        readings,
        score(lambda angle, optics: polarization.transmission(0, angle, optics)),
        score(polarization.reference),
        family="Quantum optics",
    )


def open_cavity_spectrum(site_weight=0):
    pair, records = open_spectrum.data()
    peaks = [Q(r["measured"]) for r in records]
    readings = [
        Reading("mode " + r["mode"], float(p))
        for r, p in zip(records, peaks, strict=True)
    ]
    floor = open_spectrum.affine_floor(peaks)
    corners = list(open_spectrum.pair_corners(pair))
    finite = [
        float((lo + hi) / 2)
        for lo, hi in open_spectrum.frequency_bounds(pair, site_weight)
    ]
    ref = list(open_spectrum.standard_modes(pair))

    def score(central, variations):
        worst = max(
            abs(x - p)
            for curve in variations
            for x, p in zip(curve, peaks, strict=True)
        )
        worst += open_spectrum.ROUNDING
        return Score(
            central,
            worst < floor,
            {
                "worst_error_including_print_rounding": float(worst),
                "bare_gram_min_max_error": float(floor),
            },
        )

    variations = []
    for corner in corners:
        bands = open_spectrum.frequency_bounds(corner, site_weight)
        variations.extend(zip(*bands, strict=True))
    result = paired_report(
        "open-cavity-spectrum",
        open_spectrum.SOURCE,
        "All three pair-calibrated resonances closer than the best bare link-square spacing law permits, including printed precision.",
        "Equal-site nearest-neighbor coupled-mode theory, analytic open-chain spectrum",
        "ω/ω₀",
        readings,
        score(finite, variations),
        score(ref, [open_spectrum.standard_modes(c) for c in corners]),
        family="Coupled modes",
    )
    for point, row in zip(result["comparison"]["points"], records, strict=True):
        point["published_fdtd"] = float(row["fdtd"])
        point["published_tight_binding"] = float(row["tight_binding"])
        point["published_tight_binding_next_neighbor"] = float(
            row["tight_binding_next_neighbor"]
        )
    return result


def pellegrino_cavity_lifetime():
    from quantum.energy_exchange.cavity_emission import pellegrino as p

    def score(ratio):
        prediction, input_variance = p.forecast(ratio)
        residual = prediction - p.T_NEAR
        variance = input_variance + p.T_NEAR_ERROR**2
        return Score(
            [float(prediction)],
            residual**2 <= 4 * variance,
            {
                "signed_residual_ns": float(residual),
                "calibration_error_ns": sqrt(input_variance),
                "combined_error_ns": sqrt(variance),
            },
        )

    result = paired_report(
        "pellegrino-cavity-lifetime",
        p.SOURCE,
        "Held-out lifetime within two combined errors at the printed detunings, "
        "using only the far lifetime to set the cavity-emission scale.",
        "Three-mode coupled-mode theory with mode-weighted linewidth and Purcell emission",
        "ns",
        [
            Reading(
                f"{float(p.NEAR):g} THz, central cavity",
                float(p.T_NEAR),
                float(p.T_NEAR_ERROR),
            )
        ],
        score(p.finite_ratio),
        score(p.reference_ratio),
        family="Cavity quantum optics",
    )
    result["calibration"] = {
        "far_detuning_THz": float(p.FAR),
        "far_lifetime_ns": float(p.T_FAR),
        "far_lifetime_error_ns": float(p.T_FAR_ERROR),
        "leaky_lifetime_ns": float(p.T_LEAK),
        "leaky_lifetime_error_ns": float(p.T_LEAK_ERROR),
        "assumed_detuning_offset_THz": 0.0,
    }
    return result


def caesium_pulse_walk():
    rows = list(caesium.read_walk())
    obs = [
        (f"{angle} π (nominal)", float(row["K"]), float(row["stat_se"]))
        for angle, _, row in rows
    ]
    finite = [
        caesium.walk_correlation(caesium.WALK_HOPPING_HZ, seconds)
        for _, seconds, _ in rows
    ]
    reference = [1 + sin(pi * float(angle)) ** 4 / 2 for angle, _, _ in rows]
    constant = mean(y for _, y, _ in obs)
    constant_error = rms(y - constant for _, y, _ in obs)

    def score(predictions):
        err = rms(p - y for p, (_, y, _) in zip(predictions, obs, strict=True))
        return Score(
            predictions, err < constant_error, {"best_constant_rms": constant_error}
        )

    result = paired_report(
        "caesium-pulse-walk",
        "https://doi.org/10.1103/PhysRevX.5.011003",
        "Six-angle RMS below the retrospectively best fixed-shift constant.",
        "Four-step quantum walk, analytic Leggett–Garg correlation",
        "K",
        obs,
        score([float(v) for v, _ in finite]),
        score(reference),
        family="Quantum walk",
    )
    for point, (_, seconds, row), (_, bound) in zip(
        result["comparison"]["points"], rows, finite, strict=True
    ):
        point["nominal_duration_us_reconstructed"] = float(seconds * 10**6)
        point["angle_systematic_pi"] = float(row["angle_sys_pi"])
        point["finite_correlation_error_bound"] = float(bound)
    return result


def caesium_reversal():
    with (caesium.DATA / "karski.csv").open() as stream:
        rows = [r for r in csv.DictReader(stream) if r["panel"] == "4B"]
    obs = [(r["site"], float(r["observed"]), float(r["se"])) for r in rows]
    center = next(i for i, r in enumerate(rows) if int(r["site"]) == 0)
    # Karski's effective balanced coin. An exact adjoint inverts any coin angle.
    fair_time = Q(4, 10**6)
    pulse = energy_path.propagate(
        ([1, 0], [0, 0]), 1 / (8 * fair_time), fair_time, bits=48
    )
    norm_sq = pulse.probability(0) + pulse.probability(1)
    target = [float(i == center) for i in range(len(rows))]
    finite = [float(norm_sq**12) if i == center else 0.0 for i in range(len(rows))]

    def score(curve):
        error = curve[center] - obs[center][1]
        return Score(
            curve, abs(error) <= 2 * obs[center][2], {"central_bin_residual": error}
        )

    return paired_report(
        "caesium-walk-reversal",
        "https://doi.org/10.1126/science.1174436",
        "Central site fraction after reversal within two published statistical errors, ideal apparatus.",
        "Unitary walk followed by its exact inverse",
        "site probability",
        obs,
        score(finite),
        score(target),
        family="Quantum walk",
    )


def caesium_fountain_power():
    rows = fountain.readings()
    times = fountain.transit_times(rows)
    predictions = list(fountain.power_curves(rows, times))
    holdout = [i for i, r in enumerate(rows) if r.height == 45]
    obs = [
        (
            f"{r.height} cm, {float(1000 * r.root_power**2):.4f} nW",
            float(r.fraction),
            None,
        )
        for r in rows
    ]
    finite, reference, power_law = zip(*predictions, strict=True)

    def error(curve):
        return rms(curve[i] - obs[i][1] for i in holdout)

    def score(curve):
        return Score(
            curve,
            error(curve) < error(power_law),
            {
                "held_out_45cm_rms": error(curve),
                "power_linear_45cm_rms": error(power_law),
            },
        )

    result = paired_report(
        "caesium-fountain-power",
        fountain.SOURCE,
        "With the same 32 cm first-peak calibration, lower 45 cm waveform RMS than rotation linear in incident power.",
        "Magnetic-dipole Rabi oscillation with a linear cavity field, ideal ensemble contrast",
        "F=4 fraction",
        obs,
        score(finite),
        score(reference),
        family="Atomic microwave spectroscopy",
    )
    for p, r, alt in zip(result["comparison"]["points"], rows, power_law, strict=True):
        p["flight_time_ms_from_horizontal_axes"] = float(times[r.height])
        p["power_linear_fraction"] = alt
    return result


def rubidium_polarization():
    rows = selection.readings()
    estimates = {
        model: selection.transfer(rows, model)
        for model in (
            "vector",
            "reference",
            "no handedness",
            "equal strengths",
            "mixed",
        )
    }
    keep = [i for i, r in enumerate(rows) if (r["axis"], r["q"]) != ("z", "-1")]
    obs = [
        (
            f"{rows[i]['axis']} coil, q={rows[i]['q']}",
            float(rows[i]["effective_khz"]),
            float(rows[i]["fit_se_khz"]),
        )
        for i in keep
    ]

    def error(model):
        return rms(estimates[model][i] - float(rows[i]["effective_khz"]) for i in keep)

    def score(model):
        return Score(
            [estimates[model][i] for i in keep],
            error(model) < min(error("no handedness"), error("equal strengths")),
            {
                "no_handedness_rms_khz": error("no handedness"),
                "equal_strengths_rms_khz": error("equal strengths"),
            },
        )

    result = paired_report(
        "rubidium-polarization",
        selection.SOURCE,
        "At the PE1 calibration and one rate anchor, smaller five-rate RMS than erasing helicity or assigning equal line strengths.",
        "Hyperfine product-spin matrix elements and the published spherical projections",
        "kHz",
        obs,
        score("vector"),
        score("reference"),
        family="Atomic microwave spectroscopy",
    )
    for point, i in zip(result["comparison"]["points"], keep, strict=True):
        for model in ("no handedness", "equal strengths", "mixed"):
            point[model.replace(" ", "_") + "_khz"] = estimates[model][i]
    return result


def rubidium_intensity_closure():
    rows = selection.readings()
    (target,) = (r for r in rows if (r["axis"], r["q"]) == ("x", "-1"))
    measured = float(target["effective_khz"])
    observed_se = float(target["fit_se_khz"])

    def score(model):
        pred, se = closure.rate_closure(rows, model)
        combined = sqrt(se**2 + observed_se**2)
        return Score(
            [pred],
            abs(pred - measured) <= 1.96 * combined,
            {"forecast_se_khz": se, "combined_fit_se_khz": combined},
        )

    return paired_report(
        "rubidium-intensity-closure",
        selection.SOURCE,
        "Predict the sixth rate from the other five at fixed field intensity within 1.96 combined fit standard errors.",
        "Weak-field hyperfine magnetic matrix elements and field basis completeness",
        "kHz",
        [Reading("x coil, q=-1", measured, observed_se)],
        score("counting"),
        score("hyperfine"),
        family="Atomic microwave spectroscopy",
    )


def rubidium_return_closure():
    finite, stats = return_check.forecasts(True)
    reference, ref_stats = return_check.forecasts(False)

    def score(points, values):
        return Score(
            [p[3] for p in points],
            all(abs(r) <= 1.96 * se for r, se in values.values()),
            {f"q{q}_return_residual_in_se": r / se for q, (r, se) in values.items()},
        )

    return paired_report(
        "rubidium-return-closure",
        selection.SOURCE,
        "Each late mean within 30 degrees of a forecast return must agree within 1.96 combined standard errors.",
        "Resonant Rabi oscillations with the same early readout calibration",
        "ground-state fraction",
        [Reading(*p[:3]) for p in finite],
        score(finite, stats),
        score(reference, ref_stats),
        family="Atomic microwave spectroscopy",
    )


def rubidium_waveguide_power():
    (high,) = (
        r
        for r in rows(caesium.DATA.parent / "results/waveguide_slopes.csv")
        if r["range"] == "high"
    )
    observed = float(high["cycles_per_sqrt_mW"])

    def score(reference):
        pred = waveguide.slope(reference)
        ratio = observed / pred
        return Score(
            [pred],
            abs(ratio - 1) <= 0.05,
            {
                "observed_to_nominal": ratio,
                "rectangular_accuracy_scale": 0.05,
                "published_full_scan_ratio": 0.987,
            },
        )

    return paired_report(
        "rubidium-waveguide-power",
        waveguide.SOURCE,
        "High-power fringe slope within the experiment's 5% rectangular absolute frequency scale at nominal geometry and 14 ms transit.",
        "Resonant hyperfine clock dipole in a traveling TE10 wave",
        "cycles/√mW",
        [Reading("Metered power >1 mW, 285 markers", observed)],
        score(False),
        score(True),
        family="Atomic microwave spectroscopy",
    )


def rubidium_meridian():
    r = next(
        row for row in selection.readings() if (row["axis"], row["q"]) == ("x", "-1")
    )
    observed = float(r["effective_khz"])

    def score(reference):
        predicted, low, high = meridian.target(reference)
        return Score(
            [predicted],
            low <= observed <= high,
            {"figure_sensitivity_low_khz": low, "figure_sensitivity_high_khz": high},
        )

    return paired_report(
        "rubidium-meridian-transfer",
        selection.SOURCE,
        "Sixth rate inside the forecast range from moving each of five calibration field markers by one plot pixel at fixed directions.",
        "Degree-two vector projection evaluated by complex polynomial interpolation",
        "kHz",
        [Reading("x coil, q=-1", observed, float(r["fit_se_khz"]))],
        score(False),
        score(True),
        family="Atomic microwave spectroscopy",
    )


def rubidium_chip_balance(parts=False):
    obs = []
    pred = []
    ref = []
    component_scores = []
    for r in chip.grid(chip.readings()):
        if not chip.complete(r):
            continue
        fields = {k: (r[k] + 0.5) * float(chip.BIN_G) for k in chip.FIELDS}
        obs.append(
            Reading(
                f"row {r['row']}, column {r['col']}",
                fields["plus_x"] ** 2 + fields["minus_x"] ** 2,
            )
        )
        # Predict the circular sum through the m=-1 rate sum rule, then convert to G².
        z = fields["pi_z"] * chip.rate_per_gauss("pi_z")
        y = fields["pi_y"] * chip.rate_per_gauss("pi_y")
        pred.append(2 * (z * z + y * y) / chip.rate_per_gauss("minus_x") ** 2)
        ref.append((fields["pi_z"] ** 2 + fields["pi_y"] ** 2) / 2)
        compatible = chip.compare(r, "plus_x")["bins_compatible"]
        circ_lo = sum(r[k] ** 2 for k in ("plus_x", "minus_x"))
        circ_hi = sum((r[k] + 1) ** 2 for k in ("plus_x", "minus_x"))
        lin_lo = sum(r[k] ** 2 for k in ("pi_z", "pi_y"))
        lin_hi = sum((r[k] + 1) ** 2 for k in ("pi_z", "pi_y"))
        ref_compatible = 2 * circ_lo <= lin_hi and lin_lo <= 2 * circ_hi
        component_scores.append((obs[-1].setting, compatible, ref_compatible))

    if parts:
        return component_scores

    def score(values, matches):
        return Score(
            values,
            matches == len(obs),
            {"display_compatible": matches, "complete_sites": len(obs)},
        )

    return paired_report(
        "rubidium-chip-balance",
        chip.SOURCE,
        "Circular and longitudinal intensity sums at each readable site must overlap after allowing published color quantization. This tests the printed maps.",
        "Change of basis between Cartesian and circular magnetic fields",
        "G²",
        obs,
        score(pred, sum(h for _, h, _ in component_scores)),
        score(ref, sum(s for _, _, s in component_scores)),
        family="Atomic microwave spectroscopy",
    )


def rubidium_chip_population(parts=False):
    obs, finite, reference = [], [], []
    component_scores = []
    for r in populations.readings():
        result = populations.forecast(r)
        if result["hajduch"] is None:
            continue
        obs.append(Reading(f"row {r['row']}, column {r['col']}", result["observed"]))
        finite.append(result["hajduch"])
        reference.append(result["standard"])
        component_scores.append((obs[-1].setting, result["compatible"], result["compatible"]))

    if parts:
        return component_scores
    overlaps = sum(h for _, h, _ in component_scores)

    # Both implementations use the same physical field-bin enclosure.
    def score(values):
        return Score(
            values, overlaps == len(obs), {"overlaps": overlaps, "evaluable": len(obs)}
        )

    return paired_report(
        "rubidium-chip-population",
        "https://arxiv.org/abs/1009.4651",
        "At the nominal registration, the 25-power field calibration must predict each readable 120 mW population within its field color bin and 0.02 display allowance.",
        "Single-rate resonant magnetic-dipole rotation",
        "population",
        obs,
        score(finite),
        score(reference),
        family="Atomic microwave spectroscopy",
    )


def rubidium_doubled_pulse(transfer=False):
    rows, metrics = close_pairs(transfer=transfer)
    reference, reference_metrics = close_pairs(True, transfer)

    def score(data, values):
        return Score(
            [float(p) for t, T, p, o in data],
            values["consistent_within_allowance"],
            values,
        )

    return paired_report(
        "rubidium-doubled-pulse-transfer" if transfer else "rubidium-doubled-pulse",
        "https://doi.org/10.6084/m9.figshare.23828004",
        "Mean signed loss residual on the late pairs within 5 ns of a doubling must fit 1.96 sweep jackknife errors plus the timing allowance conditional on 2 MHz. "
        + (
            "Readout calibrated on the zero pulse and one early timing pair."
            if transfer
            else "Unit population readout."
        ),
        "Resonant two-state rotation with site-resolved counting correction",
        "loss fraction",
        [
            Reading(f"{float(t):.7f} to {float(T):.7f} µs", float(o))
            for t, T, p, o in rows
        ],
        score(rows, metrics),
        score(reference, reference_metrics),
        family="Atomic spectroscopy",
    )


def diamond_returns(sample):
    from foundations.local_dynamics.motion_phase.diamond.fixture import records

    rows, models = records(sample)
    scores = [Score(p, chi <= 37.652484, {"chi_square": chi, "degrees_of_freedom": 25})
              for p, chi in models]
    return paired_report(
        "diamond-returns-" + sample,
        "https://doi.org/10.1088/1367-2630/aa9c9f",
        "The 25 signed late residuals must fit the 95% chi-square threshold "
        "under three-channel Poisson counting and propagated calibration covariance.",
        "Driven spin-1 with common detuning, axial dephasing and three nitrogen projections",
        "transition fraction",
        [Reading(f"{t} ns", y, se) for t, y, se in rows],
        *scores,
        family="Magnetic resonance",
    )


def diamond_detuning(case):
    from foundations.local_dynamics.motion_phase.diamond.detuning import fixture

    def score(data):
        groups = sorted({r[-1] for r in data})
        metrics = {g: fixture.comparison([r for r in data if r[-1] == g]) for g in groups}
        passed = all(v["rms"] < v["control_rms"] for v in metrics.values())
        flattened = {f"{g}_{k}": value for g, scores in metrics.items() for k, value in scores.items()}
        return Score([r[3] for r in data], passed, flattened)

    data = fixture.readings(case)
    reference = fixture.readings(case, reference=True)
    criteria = {
        "mirror": "Reflected frequency must beat the centre trace on the time-dependent fluorescence averaged over eleven held-out angles.",
        "phase": "At 1.25 µs the lower carrier must beat the middle carrier on the pooled, mean-centred upper-carrier waveforms at eight coil settings.",
        "ramsey": "The nominal eight-cycle-per-microsecond forecast must beat a constant fixed from training on the last 50 readings of each protocol.",
    }
    names = {"mirror": "Even spin-1 population at opposite detunings", "phase": "Single-quantum free precession with frequency-independent tips", "ramsey": "D-Ramsey phase at nominal 1 MHz detuning"}
    return paired_report(
        "diamond-detuning-" + case,
        "https://doi.org/10.1103/PhysRevApplied.17.044028" if case == "ramsey" else "https://doi.org/10.5683/SP3/DRTLGW",
        criteria[case], names[case], "fluorescence (apparatus units)",
        [Reading(r[0],r[1],r[2]) for r in data],
        score(data), score(reference), family="Magnetic resonance",
    )


def diamond_spin(case, parts=False):
    from foundations.local_dynamics.motion_phase.diamond.orientation import study

    data = study.measured()
    if case == "orientation":
        rows = list(study.orientation(data))
        readings = [Reading(prep, float(y), None) for prep, y, _, _ in rows]
        shared_floor = abs(readings[0][1] - readings[1][1]) / 2
        scores = []
        for column in (2, 3):
            values = [float(r[column]) for r in rows]
            error = rms(p - r[1] for p, r in zip(values, readings, strict=True))
            scores.append(Score(values, error < shared_floor and values[0] < 0 < values[1],
                                {"rms": error, "best_common_rms": shared_floor}))
        criterion = "Predict both signs from six other probes and beat the best common orientation-blind prediction."
    else:
        readings, predictions, standard = [], [], []
        component_scores = []
        weights = dict(study.route_weights())
        for name, probe, observed, reference in study.mixtures(data):
            readings.append(Reading(f"{name}, {probe}", float(observed), None))
            predictions.append(0.0)
            standard.append(float(reference))
            lo, hi = study.range_for_contrast((w, data[s, probe]) for s, w in weights[name].items())
            component_scores.append((readings[-1].setting, lo <= 0 <= hi, lo <= 0 <= hi))
        if parts:
            return component_scores
        outside = sum(not h for _, h, _ in component_scores)
        scores = [Score(v, outside == 0, {"outside_display_allowance": outside}) for v in (predictions, standard)]
        criterion = "Equal nominal preparation mixtures must agree on every common probe within figure decoding allowance. Measurement errors are unavailable."
    return paired_report(
        "diamond-spin-" + case, "https://arxiv.org/abs/1209.2901v2", criterion,
        "Spin-1 projector probabilities", "signed projection probability",
        readings, *scores, family="Magnetic resonance",
    )


def molecular_qutrit(case, parts=False):
    from foundations.local_dynamics.motion_phase.molecular_qutrit import study
    from foundations.local_dynamics.motion_phase.molecular_qutrit.uncertainty import native_population

    rows = study.calibrated()
    readings = []
    if case == "populations":
        component_scores = []
        for state in study.STATES:
            a, b, allowance = native_population(rows, state)
            readings.append(Reading(state, float(a-b), None))
            component_scores.append((state, abs(a-b) <= allowance, abs(a-b) <= allowance))
        if parts:
            return component_scores
        outside = sum(not h for _, h, _ in component_scores)
        scores = [Score([0.0]*len(readings), outside == 0, {"outside": outside}) for _ in range(2)]
        criterion = "The two implementations must agree on p0-p2 for all inputs within simultaneous conditional repeat allowances."
        reference = "Identical Fourier outputs"
    else:
        signals = [r for r in study.forecasts(rows) if r["source"] == case]
        for r in signals:
            for t in ("re", "im"):
                readings.append(Reading(f"{r['state']}, {r['pair']} {t}", r["measured_"+t], None))
        floor = rms(r.value for r in readings)
        scores = []
        for method in ("predicted", "fourier"):
            values = [r[f"{method}_{t}"] for r in signals for t in ("re", "im")]
            error = study.score(signals, method)
            scores.append(Score(values, error < floor, {"rms": error, "zero_rms": floor}))
        criterion = "Beat zero coherence on held-out real and imaginary echoes pooled within this route."
        reference = "Ideal qutrit Fourier transform of measured input"
    return paired_report(
        "molecular-qutrit-"+case, "https://doi.org/10.5281/zenodo.18741561",
        criterion, reference, "normalized pseudo-pure state units", readings, *scores,
        family="Molecular spin spectroscopy",
    )


def molecular_thermal(model, parts=False):
    from foundations.local_dynamics.motion_phase.molecular_qutrit.broadening import line
    from foundations.local_dynamics.motion_phase.molecular_qutrit.uncertainty import native_population

    rows = line.calibrated()
    data = [native_population(rows, s) for s in line.STATES]
    readings = [Reading(s, float(a-b), None) for s,(a,b,_) in zip(line.STATES,data)]
    raw = line.carrier_case(model)
    predicted = [a-b for a,b in zip(raw["A"], raw["B"])]
    if model.startswith("profile-"):
        preparation = "measured input" if model.endswith("measured") else "local preparation pulses"
        assumption = f"{preparation} and timing and correlation selected by 24 unrefocused controls"
    else:
        assumption = "measured input and 0.36 us spacing"
    def inside(values):
        return [abs(v-r.value) <= band for v,r,(_,_,band) in zip(values,readings,data,strict=True)]
    if parts:
        return list(zip(line.STATES, inside(predicted), inside([0.0]*len(data)), strict=True))
    def score(values):
        failures = inside(values).count(False)
        return Score(values, failures == 0, {"outside_repeat_band": failures})
    return paired_report(
        "molecular-thermal-"+model, "https://doi.org/10.5281/zenodo.18741561",
        f"Predict A minus B within the earlier simultaneous repeat allowance for every input, using thermal calibration, carrier-bin selection, {assumption}.",
        "On-resonance Fourier transform", "normalized population difference",
        readings, score(predicted), score([0.0]*len(data)), family="Molecular spin spectroscopy",
    )


def proton_receiver(case):
    from foundations.local_dynamics.motion_phase.molecular_qutrit.proton_phase.fixtures import run
    return run(case)


def rbcs_phase(parity=False, parts=False):
    from foundations.local_dynamics.motion_phase.molecular_qutrit.phase_scan import scans
    from foundations.local_dynamics.motion_phase.molecular_qutrit.phase_scan.comparison import score_sets

    if parity:
        points = [r for p in "ef" for r in scans.parity(p) if r["role"] == "held"]
        case, doi, group = "rbcs-parity-phase", "10.15128/r1bv73c047f", "panel"
        angle, unit, baseline = "phase_rad", "two-molecule parity", "first"
        criterion = "Beat the once-per-turn law on each full holdout and its central arc."
        title = "Published molecular-pair simulation interpolated at the measured phases"
        in_arc = lambda r: r["central"]
    else:
        points = scans.counts()
        case, doi, group = "rbcs-population-phase", "10.15128/r19593tv218", "scan"
        angle, unit, baseline = "phase_pi", "detected molecule number", "constant"
        criterion = "Beat the three-control constant on each of the 38 full holdouts and central arcs."
        title = "Rotating two-level population with free scale, contrast and phase"
        in_arc = lambda r: abs(r["phase_pi"]) < 1 / 3

    measured = [Reading(f"{r[group]} at {r[angle]:.5f}", r["observed"], r.get("observed_se"))
                for r in points]

    def subsets_for(key):
        return score_sets(points, group, in_arc, key, baseline)

    if parts:
        results = []
        for h, s in zip(subsets_for("prediction"), subsets_for("standard"), strict=True):
            if (h["run"], h["scope"]) != (s["run"], s["scope"]):
                raise ValueError("Mismatched molecular scan subsets")
            results.append((h["run"] + ", " + h["scope"], h["passes"], s["passes"]))
        return results

    def score(key):
        subsets = subsets_for(key)
        failures = [r for r in subsets if not r["passes"]]
        return Score([r[key] for r in points], not failures,
                     {"reserved_readings": len(points), "failed_subsets": len(failures),
                      "failed_scans": len({r["run"] for r in failures})})

    return paired_report(case, "https://doi.org/" + doi, criterion, title, unit, measured,
                         score("prediction"), score("standard"), family="Molecular rotational spectroscopy")


def calcium_ion_phase_cycle():
    from foundations.local_dynamics.motion_phase.molecular_qutrit.phase_cycle.calcium import forecasts

    results = [r for r in forecasts() if r["role"] != "calibration"]
    observed = [Reading(f"{r['run']} at {r['phase']:.5f} rad", r["observed"]) for r in results]

    def score(key):
        gains = []
        metrics = {}
        for run in ("delay", "transport"):
            for name in ("all", "arc"):
                subset = [r for r in results if r["run"] == run and
                          (name == "all" or r["role"] == "reserved arc")]
                error = rms(r[key] - r["observed"] for r in subset)
                baseline = rms(r["phase_blind"] - r["observed"] for r in subset)
                gains.append(baseline - error)
                metrics[f"{run}_{name}_rms"] = error
        return Score([r[key] for r in results], min(gains) > 0, metrics)

    return paired_report(
        "calcium-ion-phase-cycle", "https://doi.org/10.1038/s41467-024-45232-z",
        "Beat the three-control constant on each reserved arc and each complete holdout.",
        "Ramsey population with the authors' fixed one-half offset", "state population",
        observed, score("prediction"), score("standard"), family="Trapped-ion interferometry",
    )


def molecular_mixture():
    from foundations.local_dynamics.motion_phase.molecular_qutrit.pairing.mixture import invariant

    _, values = invariant()
    readings = [Reading(k, float(y), None) for k, (y, _) in values.items()]
    largest = max(abs(y) / band for y, band in values.values())
    scores = [Score([0.0] * len(readings), largest <= 1,
                    {"largest_fraction_of_repeat_band": float(largest)}) for _ in range(2)]
    return paired_report(
        "molecular-mixed-input", "https://doi.org/10.5281/zenodo.18741561",
        "All eight weighted plain-sequence readings must agree with zero within the inherited simultaneous repeat bands.",
        "Unitary evolution of the maximally mixed qutrit", "normalized echo",
        readings, *scores, family="Molecular spin spectroscopy",
    )


def collective_qubit_coupling():
    from gravity.spherical_collapse.exchange import contacts, spectra

    measured = rows(
        HERE.parent / "gravity/spherical_collapse/exchange/data/fink_fig5.csv"
    )
    points = [r for r in measured if int(r["qubits"]) > 1]
    sizes = [int(r["qubits"]) for r in points]
    readings = [
        Reading(
            f"{n} qubits, marker {r['marker_within_group']}", float(r["coupling_MHz"])
        )
        for n, r in zip(sizes, points, strict=True)
    ]
    full2 = sum(g * g for g in spectra.CALIBRATIONS)
    one = sqrt(full2 / 3)
    contact = [
        sqrt(
            full2
            * contacts.squared_collective_rate([1], [int(i < n) for i in range(3)])
        )
        for n in sizes
    ]
    reference = [sqrt(full2 * n / 3) for n in sizes]

    def score(values):
        error = [v - r.value for v, r in zip(values, readings, strict=True)]
        passed = all(
            abs(e) < min(abs(one - r.value), abs(n * one - r.value))
            for e, n, r in zip(error, sizes, readings, strict=True)
        )
        return Score(
            values,
            passed,
            {
                "single_qubit_rms_MHz": one,
                "higher_markers": len(error),
                "rms_MHz": rms(error),
                "max_abs_MHz": max(map(abs, error)),
            },
        )

    return paired_report(
        "collective-qubit-coupling",
        spectra.SOURCE,
        "For all nine higher-count splittings, beat constant and count-linear coupling errors.",
        "Tavis–Cummings collective coupling, pooled single-qubit calibration",
        "MHz",
        readings,
        score(contact),
        score(reference),
        family="Circuit QED",
    )


def sgr_a_shadow_size():
    from gravity.spherical_collapse.exchange import contacts, shadow

    measured = rows(HERE.parent / "gravity/spherical_collapse/exchange/data/sgra.csv")
    readings = [Reading(r["prior"], float(r["delta"])) for r in measured]
    bounds = [
        (float(r["credible68_low"]), float(r["credible68_high"])) for r in measured
    ]

    def score(value):
        passed = all(lo <= value <= hi for lo, hi in bounds)
        return Score(
            [value] * len(bounds), passed, {"fractional_shadow_diameter_excess": value}
        )

    interval = shadow.critical_curve(contacts.ALTERNATING)[-1]
    value = float((interval.low + interval.high) / 2)
    report = paired_report(
        "sgr-a-shadow-size",
        "https://doi.org/10.3847/2041-8213/ac6674",
        "Compare separately with both published 68% credible intervals for the common image.",
        "Nonspinning Schwarzschild critical curve",
        "fractional excess over Schwarzschild",
        readings,
        score(value),
        score(0),
        family="Spherical gravitational optics",
    )
    for p, (lo, hi) in zip(report["comparison"]["points"], bounds, strict=True):
        p.update(credible68_low=lo, credible68_high=hi)
    return report


def s2_moving_clock():
    from gravity.orbits.s2_redshift import observations

    archives = rows(observations.DATA.parent / "results/velocities.csv")
    measured, predicted, reference, control = [], [], [], []
    for r, obs in zip(archives, observations.spectra(), strict=True):
        assert (r["date"], float(r["mjd"]), r["instrument"]) == (
            obs.date,
            obs.mjd,
            obs.instrument,
        )
        if obs.date < "2018":
            continue
        measured.append(
            Reading(f"{obs.date} {obs.instrument}", obs.velocity, obs.sigma)
        )
        load = float(r["load"])
        kinetic = float(r["speed_squared_over_c2"])
        orbital = float(r["clock_free_term_on_exchange_orbit_km_s"])
        predicted.append(orbital + observations.spectral_clock_term(load, kinetic))
        reference.append(orbital + (299792.458 * load / 2 + 299792.458 * kinetic / 2))
        control.append(float(r["control_km_s"]))

    def errors(values):
        return [v - m.value for v, m in zip(values, measured, strict=True)]

    baseline = rms(errors(control))

    def score(values):
        e = errors(values)
        return Score(
            values,
            rms(e) < baseline,
            {
                "rms_km_s": rms(e),
                "mean_signed_km_s": mean(e),
                "control_rms_km_s": baseline,
            },
        )

    return paired_report(
        "s2-moving-clock",
        observations.SOURCE,
        "Predict the 19 reserved 2018 velocities with lower RMS error than an orbit separately fitted without the clock terms.",
        "First-post-Newtonian stellar orbit and relativistic redshift",
        "km/s",
        measured,
        score(predicted),
        score(reference),
        family="Galactic-center spectroscopy",
    )


def microwave_mirror_phase():
    from quantum.energy_exchange.directional_scattering import comparison, data

    entries = [r for r in comparison.predictions() if r[0].split == "test"]
    readings = [Reading(f"{r.port} {r.alpha:+d} deg", y) for r, y, *_ in entries]

    def score(index):
        pred = [e[index] for e in entries]
        err = [p - r.value for p, r in zip(pred, readings, strict=True)]
        passed = True
        metrics = {}
        for port in data.PORTS:
            z = [(e[index] - e[1], 1 - e[1]) for e in entries if e[0].port == port]
            fit, flat = zip(*z, strict=True)
            metrics[port + "_rms"] = rms(fit)
            passed = passed and rms(fit) < rms(flat)
        metrics["mean_signed"] = mean(err)
        metrics["two_path_rms"] = rms([e[4] - e[1] for e in entries])
        return Score(pred, passed, metrics)

    return paired_report(
        "microwave-mirror-phase",
        data.SOURCE,
        "Improve on a phase-blind forecast in each of the four Stokes ports at all 56 held-out settings pooled per port.",
        "Published two-qubit Floquet waveguide QED",
        "power / mean of four controls",
        readings,
        score(2),
        score(3),
        family="Microwave scattering",
    )


def giant_atom_port_lifetime():
    from quantum.energy_exchange.directional_scattering import passive

    coupling, sweep = passive.forecast()
    observed = [Reading(f"{f:.6f} GHz", y) for f, y, _, _ in sweep]
    best_flat = mean(r.value for r in observed)
    baseline = rms([r.value - best_flat for r in observed])

    def score(i):
        pred = [r[i] for r in sweep]
        errs = [v - r.value for v, r in zip(pred, observed, strict=True)]
        return Score(
            pred,
            rms(errs) < baseline,
            {
                "rms_per_us": rms(errs),
                "mean_signed_per_us": mean(errs),
                "best_constant_rms_per_us": baseline,
                "splitting_coupling_MHz": coupling,
            },
        )

    return paired_report(
        "giant-atom-port-lifetime",
        passive.SOURCE,
        "Predict the protected two-contact decay curve outside the 10 MHz dark calibration region with less RMS error than the best constant.",
        "Two-contact waveguide QED",
        "inverse microseconds",
        observed,
        score(2),
        score(3),
        family="Microwave scattering",
    )


def hydrogen_extra_width(helium=False, link_field=False, *, additional_width=True):
    from quantum.electron_current.radiation.hydrogen import width_records

    data = list(width_records(helium))
    observed = [
        Reading(r["campaign"], float(r["observed_ns"]), float(r["quoted_ns"]))
        for r in data
    ]

    def score(pred):
        errors = [
            abs(v - r.value) / r.standard_error
            for v, r in zip(pred, observed, strict=True)
        ]
        return Score(pred, max(errors) <= 2, {"maximum_quoted_errors": max(errors)})

    case = "helium-ion-extra-width" if helium else "hydrogen-extra-width"
    criterion = "With the ordinary rate fixed, test a second equal integrated width against each measured 2p lifetime within two quoted errors."
    if link_field and not additional_width:
        raise ValueError("The separate link-field model has no extra-width switch")
    key = "doubled_ns" if additional_width else "ordinary_ns"
    candidate = score([float(r[key]) for r in data])
    if link_field:
        from quantum.electron_current.radiation.plaquette import dipole

        case = "helium-plaquette-lifetime" if helium else "hydrogen-plaquette-lifetime"
        criterion = "Each measured 2p lifetime must agree within two quoted errors, over every finer cell at the same calibration."
        state = dipole(2 if helium else 1)
        lo, hi = state.lifetime_ns.low, state.lifetime_ns.high
        centre = float((state.at_spacing_ns.low + state.at_spacing_ns.high) / 2)
        worst = max(max(abs(v-r["observed_ns"]) for v in (lo, hi))/r["quoted_ns"] for r in data)
        candidate = Score([centre] * len(data), worst <= 2, {"maximum_quoted_errors": float(worst)})
    result = paired_report(
        case,
        ", ".join(r["source"] for r in data),
        criterion,
        "Nonrelativistic hydrogenic E1 length form, ordinary photon modes",
        "ns",
        observed,
        candidate,
        score([float(r["length_ns"]) for r in data]),
        family="Atomic radiation",
    )
    if link_field:
        for point in result["comparison"]["points"]:
            point["refinement_bounds_ns"] = [float(lo), float(hi)]
    return result


def hydrogen_impact(ratio=False):
    from quantum.electron_current.radiation import impact

    data = list(impact.records(ratio))
    readings = [
        Reading(
            f"{r['energy_eV']} eV, {r['angle_deg']} deg", r["observed"], r["quoted"]
        )
        for r in data
    ]

    def score(key):
        metrics = {}
        passed = True
        for energy in sorted({r["energy_eV"] for r in data}):
            errors = [
                abs(r[key] - r["observed"]) / r["quoted"]
                for r in data
                if r["energy_eV"] == energy
            ]
            count = sum(v <= (3 if ratio else 2) for v in errors)
            metrics[f"within_tolerance_{energy}_eV"] = count
            passed = passed and (
                count == len(errors) if ratio else 2 * count >= len(errors)
            )
        return Score([r[key] for r in data], passed, metrics)

    return paired_report(
        "hydrogen-impact-ratio" if ratio else "hydrogen-impact-angle",
        ", ".join((impact.SOURCES[int(ratio)], impact.SOURCES[2])),
        "Match all six elastic to inelastic ratios within three quoted errors."
        if ratio
        else "At each incident energy, match at least half the measured differential cross sections within two quoted errors.",
        "Bray, Madison and McCarthy coupled-channel optical calculation",
        "elastic / summed n=2 differential cross section"
        if ratio
        else "Bohr radius squared per steradian",
        readings,
        score("hajduch"),
        score("cco"),
        family="Electron–hydrogen collisions",
    )


def mercury_perihelion():
    beta, gamma = mercury.field_ppn()
    observed, sigma = -2.7e-5, 3.9e-5
    reading = Reading("MESSENGER with Cassini curvature calibration", observed, sigma)
    def score(b, g):
        value = float(b-1)
        return Score([value], abs(value-observed) <= 2*sigma,
                     {"precession_arcsec_century": float(mercury.precession(b, g)),
                      "residual_in_quoted_errors": (value-observed)/sigma})
    result = paired_report(
        "mercury-perihelion", "https://doi.org/10.3847/1538-3881/aa5be2",
        "The smooth exterior beta minus one must match the published ranging fit within two quoted errors.",
        "Schwarzschild exterior in general relativity", "beta minus one", [reading],
        score(beta, gamma), score(1, 1), family="Solar-system dynamics",
    )
    from foundations.local_dynamics.contact_clock.measurements import mercury as contact_mercury
    result["contact_exchange"] = contact_mercury(observed, sigma)
    return result


def gravity_probe_a():
    from gravity.spherical_collapse.collapse import response_slope

    reading = Reading("1976 rocket maser, Doppler-compensated fitted gain", 2.5, 70.0)
    # The clock factor is sqrt(1-F(x)) and the shared local speed budget has
    # the usual kinetic coefficient. The unit propagation correction uses the tracked trajectory.
    def score(potential_gain, kinetic_gain, transfer_gain):
        if not potential_gain == kinetic_gain == transfer_gain:
            # The published combined slope alone cannot reweight the three time templates.
            return Score([None], False, {})
        value = float(10**6 * (potential_gain-1))
        residual = value - reading.value
        return Score([value], abs(residual) <= 2 * reading.standard_error,
                     {"residual_in_quoted_errors": residual / reading.standard_error})
    return paired_report(
        "gravity-probe-a-clock", "https://doi.org/10.1103/PhysRevLett.45.2081",
        "The predicted gain must agree with the reported slope within two total quoted errors.",
        "GR clock and radio transfer on the tracked trajectory", "gain minus one (ppm)",
        [reading], score(response_slope(Q(0), False), 1, 1), score(1, 1, 1),
        family="Moving clocks in terrestrial gravity",
    )


def mercury_ranges(beta=None):
    field_beta, gamma = mercury.field_ppn()
    values = list(mercury.forecast(field_beta if beta is None else beta, gamma))
    readings = [Reading(date, m[0]) for date, m in values]
    original_rms = rms([m[0] for _, m in values])
    def score(index):
        prediction = [m[index] for _, m in values]
        residuals = [m[index]-m[0] for _, m in values]
        return Score(prediction, rms(residuals) < original_rms,
                     {"forecast_rms_m": rms(residuals), "forecast_mean_m": mean(residuals),
                      "unadjusted_de430_rms_m": original_rms,
                      "typical_pass_delay_m": 299792458*7e-9/2,
                      "typical_receiver_noise_m": 299792458*2e-9/2})
    result = paired_report(
        "mercury-linear-clock" if beta == Q(3, 2) else "mercury-range",
        "https://ssd.jpl.nasa.gov/dat/planets/messenger.txt",
        "Forecast the 220 late pass ranges more accurately in RMS than the unadjusted DE430 ephemeris.",
        "GR with identical DE430 perturbers and training observations",
        "one-way equivalent m relative to DE430", readings, score(1), score(2),
        family="Solar-system dynamics",
    )
    if beta == Q(3, 2):
        from gravity.orbits.mercury.station_calibration import controls

        result["station_controls"] = controls()
    return result


def evaluate(preparation="ideal", case=None):
    """Run named measurements. The microwave supplement requires an explicit case."""
    providers = routes(preparation)
    if case is None:
        return [route.evaluate() for route in providers.values()]
    if case in providers:
        return [providers[case].evaluate()]
    from . import hoi
    if case in hoi.CASES:
        return [hoi.report(case)]
    raise ValueError(f"Unknown measurement case {case}")
