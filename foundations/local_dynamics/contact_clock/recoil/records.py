"""One differential fall, one gyroscope direction and the sum of two satellite nodes."""

from fractions import Fraction as Q
from hashlib import sha256
from pathlib import Path

from foundations.local_dynamics.free_clock.blocking.interval import PI, SCALE
from gravity.orbits.finite_frame_dragging import cos_bounds
from gravity.orbits.geodetic.records import DATA as GYRO_DATA
from gravity.orbits.geodetic.transport import ANGLE, MEAN_AXIS, YEAR
from gravity.static_fields.compare_static_gravity import root_bounds
from gravity.static_fields.finite_gravity import rational
from simulator.comparison import Reading, Score, paired_report, rows

from .pair import current_strength

DATA = Path(__file__).parent / "data"
G = Q("6.67430e-11")
SPIN = Q("5.86029e33")  # Earth, EGM2008 zero-tide terrestrial angular momentum
C = 299792458
PI_LOW, PI_HIGH = Q(PI.lo, SCALE), Q(PI.hi, SCALE)


def ranging_day():
    """Inventory the two archived daily CRD files used as a ranging-data control."""
    inventory = []
    for satellite in ("lares2", "lageos1"):
        filename = f"{satellite}_20240701.np2"
        data = (DATA / filename).read_bytes()
        lines = [
            line.lower().split()
            for line in data.decode("ascii").splitlines()
            if line.strip()
        ]
        if {r[1] for r in lines if r[0] == "h3"} != {satellite}:
            raise ValueError(f"Unexpected satellite in {filename}")
        sessions = [r for r in lines if r[0] == "h4"]
        if not sessions or any(r[1] != "1" or r[-2] != "2" for r in sessions):
            raise ValueError(f"Expected two-way normal-point sessions in {filename}")
        times = [Q(r[2]) for r in lines if r[0] == "11"]
        inventory.append(
            dict(
                satellite=satellite,
                sessions=len(sessions),
                stations=len({r[2] for r in lines if r[0] == "h2"}),
                normal_points=len(times),
                flight_seconds=[float(min(times)), float(max(times))],
                sha256=sha256(data).hexdigest(),
                source=f"https://edc.dgfi.tum.de/pub/slr/data/npt_crd_v2/{satellite}/2024/{filename}",
            )
        )
    return inventory


def spin_drift(radius, k):
    """Signed west-axis drift, circular polar orbit, mas per Julian year."""
    r, k = map(rational, (radius, k))
    if r <= 0:
        raise ValueError("Use a positive orbital radius")
    dec = Q("16.84126106") / 180
    low = cos_bounds(dec * PI_HIGH, SCALE)[0]
    high = cos_bounds(dec * PI_LOW, SCALE)[1]
    scale = -k * G * SPIN * YEAR * ANGLE / (8 * C**2 * r**3)
    ends = (scale * low / PI_HIGH, scale * high / PI_LOW)
    return min(ends), max(ends)


def _score(value, observed, tolerance):
    residual = float(value) - observed.value
    return Score(
        [float(value)], abs(residual) <= tolerance, {"signed_residual": residual}
    )


def gyro_report():
    records = {r["record"]: r for r in rows(GYRO_DATA / "gyroscopes.csv")}
    data = records["Joint"]
    obs = Reading(
        "Corrected joint west–east drift of the four gyroscopes",
        float(data["west_east_mas_year"]),
        float(data["west_east_se_mas_year"]),
    )
    k = current_strength("relative")
    radius = 1000 * MEAN_AXIS
    low, high = spin_drift(radius, k)
    ext = float(sum(spin_drift(radius, current_strength("external"))) / 2)
    tol = 1.96 * obs.standard_error
    result = paired_report(
        "gpb-frame-dragging",
        "https://doi.org/10.1103/PhysRevLett.106.221101",
        "Within 1.96 reported standard errors of the corrected joint west–east drift.",
        "General relativity, published flight-orbit prediction",
        "mas per Julian year",
        [obs],
        _score((low + high) / 2, obs, tol),
        _score(records["Mission GR"]["west_east_mas_year"], obs, tol),
        family="General relativity",
    )
    result.update(
        current_coefficient=int(k),
        arithmetic_width=float(high - low),
        finite_radius_range_mas_year=[
            float(spin_drift(7017900, k)[0]),
            float(spin_drift(7018200, k)[1]),
        ],
        external_frame={
            "prediction": ext,
            "residual": ext - obs.value,
            "minus_reference": ext - float(records["Mission GR"]["west_east_mas_year"]),
        },
        common_campaign="gpb-geodetic-drift",
    )
    return result


def node(axis_m, eccentricity, k, days=14):
    """Secular orbit-plane rotation in mas over the stated arc, for a Kepler ellipse."""
    a, e, k, t = map(rational, (axis_m, eccentricity, k, days))
    if a <= 0 or t <= 0 or not 0 <= e < 1:
        raise ValueError("Use a positive elliptic orbit and arc duration")
    el, eh = root_bounds(1 / (1 - e**2) ** 3, SCALE)
    factor = k * G * SPIN * ANGLE * t * 86400 / (2 * C**2 * a**3)
    ends = (factor * el / PI_HIGH, factor * eh / PI_LOW)
    return min(ends), max(ends)


def node_report():
    (data,) = rows(DATA / "combined_nodes.csv")
    orbits = rows(DATA / "satellite_orbits.csv")
    obs = Reading(
        "LARES-2 plus LAGEOS, GEODYN II fitted spin arc over 14 days",
        float(data["arc_mas"]),
        float(data["arc_formal_se_mas"]),
    )

    def arcs(k):
        return {
            r["satellite"]: node(
                r["semimajor_axis_m"], r["eccentricity"], k, data["days"]
            )
            for r in orbits
        }

    def sum_rates(components):
        return sum((lo + hi) / 2 for lo, hi in components.values())

    measured_arcs = arcs(current_strength("relative"))
    pred = sum_rates(measured_arcs)
    ref = sum_rates(
        arcs(4)
    )  # Matched Lense–Thirring rate at the published orbital elements.
    ext = float(sum_rates(arcs(current_strength("external"))))
    systematic = float(data["normalized_systematic_budget"]) * float(ref)
    tol = 1.96 * obs.standard_error + systematic
    result = paired_report(
        "lares-combined-nodes",
        data["source"],
        "Within 1.96 formal errors plus the authors’ separate systematic budget in the 14-day nodal sum.",
        "Lense–Thirring secular rate on the same two mean orbits",
        "mas per 14 days",
        [obs],
        _score(pred, obs, tol),
        _score(ref, obs, tol),
        family="General relativity",
    )
    result.update(
        satellite_mas={
            name: float((lo + hi) / 2) for name, (lo, hi) in measured_arcs.items()
        },
        arithmetic_width_mas=float(sum(hi - lo for lo, hi in measured_arcs.values())),
        systematic_budget_mas=systematic,
        orbit_fit={
            key: float(data[key])
            for key in (
                "normalized",
                "normalized_statistical_error",
                "normalized_systematic_budget",
                "fitted_k1_mas",
                "k1_formal_se_mas",
            )
        },
        model_normalized={
            rule: float(current_strength(rule) / 4) for rule in ("relative", "external")
        },
        external_frame={
            "prediction": ext,
            "residual": ext - obs.value,
            "minus_reference": ext - float(ref),
        },
    )
    return result
