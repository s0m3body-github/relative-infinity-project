"""Solar energy and particle fluxes against two separate determinations of the rate of GM."""

import csv
from collections import defaultdict
from datetime import date, timedelta
from fractions import Fraction as F
from functools import lru_cache
from math import pi
from statistics import fmean

from gravity.qs_vir_redshift.prediction import C, GM
from gravity.static_fields.compare_static_gravity import root_bounds
from gravity.tungsten_phase.apparatus import G, G_SIGMA
from .extract import DATA
from .work import local_work

AU = 149597870700
YEAR = 31557600
C_SI = C * 1000
GM_SI = GM * 10**9
MASS = float(GM_SI) / G
GEOMETRIC_MASS = GM_SI / C_SI**2
AREA_TIME = 4 * pi * AU**2 * YEAR * 1e14 / MASS
POWER_FACTOR = AREA_TIME / float(C_SI**2)
# Atomic masses count the electrons carried with the fully ionized wind.
HYDROGEN, HELIUM = 1.67353e-27, 6.64648e-27
MEV = 1.602176634e-13
EPM = "https://doi.org/10.1051/0004-6361/202039893"
MESSENGER = "https://www.nature.com/articles/s41467-017-02558-1/tables/2"


def rows(name):
    with (DATA / name).open(newline="") as stream:
        return list(csv.DictReader(stream))


def mass_flow(row):
    return (
        1e4
        * AREA_TIME
        * (HYDROGEN * float(row["proton_flux"]) + HELIUM * float(row["alpha_flux"]))
    )


def wind_scan(uly, omni, first, last):
    # First southern extremum to last northern extremum, including plateaus at the quoted precision.
    candidates = [r for r in uly if first <= int(r["utc"][:4]) <= last]
    start = min(candidates, key=lambda r: (float(r["latitude_deg"]), r["utc"]))
    end = max(candidates, key=lambda r: (float(r["latitude_deg"]), r["utc"]))
    selected = [r for r in candidates if start["utc"] <= r["utc"] <= end["utc"]]
    sectors = defaultdict(list)
    for r in selected:
        sectors[int(r["solid_angle_bin"])].append(r)
    bins = []
    for sector in range(10):
        samples = sectors[sector]
        estimates = []
        for shift in (True, False):
            total_u = total_e = weight = 0
            for r in samples:
                t = date.fromisoformat(r["utc"]) - timedelta(
                    days=round(float(r["lag_days"])) if shift else 0
                )
                if t in omni:
                    n = int(r["n"])
                    total_u += n * mass_flow(r)
                    total_e += n * mass_flow(omni[t])
                    weight += n
            if weight == 0:
                raise ValueError(
                    f"No paired wind measurements in {first} sector {sector}"
                )
            estimates.append((total_u / total_e, weight))
        hours = sum(int(r["n"]) for r in samples)
        bins.append(
            dict(
                sector=sector,
                ulysses_hours=hours,
                paired_hours=estimates[0][1],
                ulysses_rate=sum(int(r["n"]) * mass_flow(r) for r in samples) / hours,
                transfer=estimates[0][0],
                same_date_transfer=estimates[1][0],
            )
        )
    return dict(
        start=start["utc"],
        end=end["utc"],
        latitude_deg=[float(start["latitude_deg"]), float(end["latitude_deg"])],
        transfer=fmean(b["transfer"] for b in bins),
        same_date_transfer=fmean(b["same_date_transfer"] for b in bins),
        ulysses_rate=fmean(b["ulysses_rate"] for b in bins),
        bins=bins,
    )


def neutrino_flux():
    vals = [0.0, 0.0, 0.0]
    for r in rows("neutrino.csv"):
        n = float(r["flux_cm2_s"])
        # Move reported statistical and systematic scales together to show sensitivity, without assuming independence.
        flux = (
            n,
            n - float(r["stat_minus"]) - float(r["syst_minus"]),
            n + float(r["stat_plus"]) + float(r["syst_plus"]),
        )
        energies = [
            float(r[k]) for k in ("mean_MeV", "lower_mean_MeV", "upper_mean_MeV")
        ]
        for i in range(3):
            vals[i] += flux[i] * energies[i] * MEV * 1e4
    return vals


def boundary_rates(net_loss):
    """Report instantaneous annualized rates and the quadratic work term for a separate finite packet."""
    d2 = 1 - 2 * GEOMETRIC_MASS / AU
    lo, hi = root_bounds(d2, 10**35)
    loss = F(str(net_loss))
    # For one exterior reference year transfer m*loss*D*1e-14 in local energy.
    # Exact finite work divided by m, in observed units. The D² term is the GR luminosity balance.
    standard = -loss * d2
    # Finite centered work on two shells at the one-AU boundary, timed with its local clock.
    packet = F(1)

    def finite_rate(d):
        q = AU * (1 - d)
        gain = local_work(q + packet, q - packet, AU) / (2 * packet)
        return -loss * gain * d

    ends = sorted((finite_rate(lo), finite_rate(hi)))
    correction = -GEOMETRIC_MASS * loss**2 * d2 / (2 * AU * 10**14)
    return dict(
        predicted=float(sum(ends) / 2),
        standard=float(standard),
        rate_enclosure=list(map(str, ends)),
        finite_correction=float(correction),
        boundary_clock_enclosure=[str(lo), str(hi)],
    )


def mission_windows(uly):
    """Equal-solid-angle means in overlapping 11.2-year windows using only SWOOPS."""
    results = []
    for year in range(1990, 1998):
        start = date(year, 1, 1)
        end = start + timedelta(days=round(11.2 * 365.25))
        bins = defaultdict(list)
        for r in uly:
            if start <= date.fromisoformat(r["utc"]) < end:
                bins[int(r["solid_angle_bin"])].append(r)
        means = []
        for i in range(10):
            observations = bins[i]
            means.append(
                sum(int(r["n"]) * mass_flow(r) for r in observations)
                / sum(int(r["n"]) for r in observations)
            )
        results.append(
            dict(
                start=start.isoformat(),
                end_exclusive=end.isoformat(),
                rate=fmean(means),
            )
        )
    return results


@lru_cache
def solar_result():
    uly = rows("ulysses.csv")
    omni = {date.fromisoformat(r["utc"]): r for r in rows("omni.csv")}
    tsi = rows("irradiance.csv")
    scans = [
        wind_scan(uly, omni, a, b)
        for a, b in [(1994, 1995), (2000, 2001), (2006, 2008)]
    ]
    transfers = [s["transfer"] for s in scans]
    nu = neutrino_flux()
    rates = {}
    for case, lo, hi, observed, se, ephem in (
        ("solar-mass-loss-epm", "2003-02-25", "2017-12-31", -10.2, 1.4 / 3, None),
        ("solar-mass-loss-messenger", "2008-01-14", "2015-04-30", -6.130, 1.47, 3.14),
    ):
        light = [r for r in tsi if lo <= r["utc"] <= hi]
        particles = [r for t, r in omni.items() if lo <= t.isoformat() <= hi]
        irradiance = fmean(float(r["tsi_W_m2"]) for r in light)
        photon = irradiance * POWER_FACTOR
        p_accuracy = (
            fmean(float(r["absolute_1sigma_W_m2"]) for r in light) * POWER_FACTOR
        )
        neutrino = nu[0] * POWER_FACTOR
        ecliptic = fmean(mass_flow(r) for r in particles)
        wind = ecliptic * fmean(transfers)
        totals = boundary_rates(photon + neutrino + wind)
        gain = float(1 - 2 * GEOMETRIC_MASS / AU)
        # One measured rate per campaign gives a line in (g, k_rad) at fixed wind and infall.
        radiation = gain * (photon + neutrino)
        sensitivity = [
            boundary_rates(
                photon + nu[2] * POWER_FACTOR + p_accuracy + max(transfers) * ecliptic
            )["predicted"],
            boundary_rates(
                photon
                + nu[1] * POWER_FACTOR
                - p_accuracy
                + min(transfers) * ecliptic
                - 1
            )["predicted"],
        ]
        rates[case] = dict(
            **totals,
            period=[lo, hi],
            observed=observed,
            orbit_se=se,
            ephemeris_change=ephem,
            calendar_days=(date.fromisoformat(hi) - date.fromisoformat(lo)).days + 1,
            irradiance_days=len(light),
            irradiance_W_m2=irradiance,
            photon=photon,
            photon_accuracy=p_accuracy,
            neutrino=neutrino,
            neutrino_sensitivity=[nu[1] * POWER_FACTOR, nu[2] * POWER_FACTOR],
            wind=wind,
            ecliptic=ecliptic,
            wind_scan_span=[min(transfers) * ecliptic, max(transfers) * ecliptic],
            wind_days=len(particles),
            wind_hours=sum(int(r["n"]) for r in particles),
            prediction_sensitivity=sensitivity,
            rate_with_published_wind=boundary_rates(photon + neutrino + 4.8)[
                "predicted"
            ],
            k_radiation_at_fixed_g=(-observed - gain * wind) / radiation,
            k_se_orbit=se / radiation,
            g_drift_at_unit_radiation=observed - totals["predicted"],
        )
    return dict(
        ulysses_valid_hours=sum(int(r["n"]) for r in uly),
        omni_valid_hours=sum(int(r["n"]) for r in omni.values()),
        sorce_valid_days=len(tsi),
        G=G,
        G_sigma=G_SIGMA,
        wind_scans=scans,
        ulysses_windows=mission_windows(uly),
        neutrino_W_m2=nu,
        rates=rates,
    )


def rate_report(case):
    from simulator.evidence import Reading, Score, paired_report

    r = solar_result()["rates"][case]

    def score(key):
        pull = (r[key] - r["observed"]) / r["orbit_se"]
        return Score(
            [r[key]],
            abs(pull) <= 1.96,
            dict(
                orbit_only_pull=pull,
                photon=r["photon"],
                neutrino=r["neutrino"],
                wind=r["wind"],
                wind_low=r["wind_scan_span"][0],
                wind_high=r["wind_scan_span"][1],
                prediction_low=r["prediction_sensitivity"][0],
                prediction_high=r["prediction_sensitivity"][1],
                g_drift_at_unit_radiation=r["g_drift_at_unit_radiation"],
            ),
        )

    return paired_report(
        case,
        EPM if case.endswith("epm") else MESSENGER,
        "Within 1.96 reported orbital standard errors at fixed G, zero infall and nominal fluxes. Wind, time coverage and ephemeris sensitivities are separate.",
        "GR spherical energy balance with identical incident fluxes",
        "1e-14 per Julian year",
        [Reading("fractional solar GM rate", r["observed"], r["orbit_se"])],
        score("predicted"),
        score("standard"),
        family="General relativity",
    )
