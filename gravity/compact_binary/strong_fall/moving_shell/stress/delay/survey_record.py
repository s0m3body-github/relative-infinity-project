"""Offline score of a frozen stellar response on independent survey exposures."""

import json
from functools import cache
from pathlib import Path
from simulator.comparison import Reading, paired_report
from .. import records as binary
from . import fraction, material, records

HERE = Path(__file__).parent
SOURCE = "https://irsa.ipac.caltech.edu/Missions/ztf.html"


def optical_calibrations(period, measured):
    """Test both sides of one share cut with independent stellar calibration data."""
    masses = ((0.247, 0.015), (0.49, 0.02))

    def fastest(beta, cells=12):
        return material.profile_ranges(period, 2, cells, beta, masses=masses)[0] * 1e12

    j_days = binary.PDAYS
    j_period = float(j_days) * 86400
    low_mass = 0.166
    f = (11.44 / 12.44, 11.96 / 12.96)
    short_ns = material.kelvin_time(low_mass * 11.44, 30000 / records.geometry.C)
    weak = binary.material(j_days, ".166", "11.44")

    def slowest(beta, max_wd_time):
        l, _ = material.circular_box(j_period, (0, max_wd_time), (0, short_ns), f, beta)
        return l * weak

    def from_radius(r):
        return slowest(0.06, material.kelvin_time(low_mass, r * material.SOLAR_RADIUS))

    observed = list(map(float, binary.chime_band()[2]))
    lo, hi = 0.075, 0.092
    for _ in range(45):
        mid = (lo + hi) / 2
        if from_radius(mid) < observed[0]:
            lo = mid
        else:
            hi = mid
    from_g = material.kelvin_time(
        0.178, material.gravity_radius(0.178, 6.035 - 2 * (0.032 + 0.06))
    )
    return dict(
        boundary_fraction=0.06,
        brown_masses_solar=masses,
        j0348_radius_solar=[0.065, 0.005],
        j0348_observed_fs=observed,
        survey_band=measured,
        j0348_slowest_at_most_six_percent_fs=from_radius(0.075),
        j0651_fastest_at_six_and_hundred_percent=[fastest(0.06), fastest(1.0)],
        j0651_fastest_at_weak_witness=[fastest(0.115), fastest(0.125)],
        j0348_necessary_radius_at_six_percent=lo,
        j0348_three_sigma_author_radius=[0.046, 0.092],
        j0348_gravity_only_slowest_4p5_percent_fs=slowest(0.045, from_g),
        j0651_five_percent_fastest=fastest(0.05),
        j0651_prompt_example=dict(
            m1=0.277,
            m2=0.520,
            rate=records.eclipses.material_decay(period, 0.277, 0.520) * 1e12,
        ),
        mass_source="https://arxiv.org/abs/1604.04269",
        radius_source=binary.VLT,
    )


def timing_measurement():
    fit = json.loads((HERE / "results" / "survey-fit.json").read_text())
    obs = fit["scan"][0][0]
    unc = fit["uncertainty"]
    lo, _, hi = unc["percentiles_2p5_50_97p5"]
    controls = [
        v[0] for v in (*unc["controls"].values(), *unc["clock_shift_seconds"].values())
    ]
    envelope = max(abs(obs - v) for v in controls)
    return fit, (lo - envelope, hi + envelope), envelope


@cache
def report():
    fit, measured, envelope = timing_measurement()
    _, _, p, _, _ = records.eclipses.reduction("journal")
    obs = fit["scan"][0][0]
    unc = fit["uncertainty"]
    lo, _, hi = unc["percentiles_2p5_50_97p5"]
    full_range = lambda beta: [r * 1e12 for r in material.profile_ranges(p, 2, 8, beta)]
    box = full_range(0.25)
    family = [full_range(0.24)[0], full_range(0.26)[1]]
    rates = fraction.j0651_central_rates(p)
    trial = binary.band_score(rates["quarter"] * 1e12, box, measured)
    # A physical stellar calibration in the *same* two-error region.
    witness = records.eclipses.material_decay(p, 0.277, 0.52) * 1e12
    ref = binary.band_score(rates["prompt"] * 1e12, full_range(0), measured)
    assert measured[0] < witness < measured[1]
    result = paired_report(
        "j0651-ztf-frozen-delay",
        SOURCE,
        "Intersect the night-resampled 95% survey timing interval enlarged by the largest stated sensitivity shift, over two stellar errors and zero-to-synchronous spin. Freeze one quarter of the amplitude in material storage.",
        "Prompt GR quadrupole using the same optical masses, radii, spin allowance and four early eclipse groups",
        "10^-12 s/s orbital period derivative",
        [Reading("2018–2025 ZTF photometry, early journal clock", obs, unc["sd"])],
        trial,
        ref,
        family="General relativity",
    )
    # For each orbit T(beta) is convex. Maximum power on [.20,1] is at an endpoint.
    capped = [full_range(0.20)[0], full_range(1.0)[0]]
    result.update(
        optical_calibrations=optical_calibrations(p, measured),
        fastest_endpoints_beta_20pct_to_one=capped,
        two_error_family_enclosure=family,
        interval_share=[0.24, 0.26],
        prompt_witness=dict(m1=0.277, m2=0.52, spin=0, rate=witness),
        raw_count=fit["raw_rows"],
        usable=fit["usable_rows"],
        nights=fit["nights"],
        bootstrap=[lo, hi],
        sensitivity_shift=envelope,
        nearby_alias_delta_square=fit["scan"][1][-1] - fit["scan"][0][-1],
        sources=[
            SOURCE,
            "https://doi.org/10.1088/2041-8205/737/1/L23",
            "https://arxiv.org/abs/1208.5051",
            "https://irsa.ipac.caltech.edu/docs/program_interface/ztf_lightcurve_api.html",
        ],
    )
    return result
