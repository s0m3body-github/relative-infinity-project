"""Finite shell with a material length set by an internal echo or by fixed rods."""

from fractions import Fraction as Q
from pathlib import Path

from gravity.static_fields.finite_gravity import rational
from simulator.comparison import Reading, Score, paired_report, rows

from .law import active, rate, shell, derivatives


def rod_work(load, radius, empty_radius, tension, rule="transfer"):
    """Standing signal plus a constant reversible work per unit length."""
    r, r0, t = map(rational, (radius, empty_radius, tension))
    if min(r, r0, t) <= 0:
        raise ValueError("Both lengths and the calibrated tension must be positive")
    return t * (r + (r0 * rate(load, rule)) ** 2 / r)


def _radius_at_load(load, rule):
    """Bracket the material radius on the calibrated weak branch, B/R0=100."""
    f, a = rate(load, rule), active(load, rule)
    if load == 0:
        return f, f
    lo, hi = Q(9, 10), f
    for _ in range(68):
        mid = (lo + hi) / 2
        if (f * f - mid * mid) * (1 - mid / 100) > f * a * load:
            lo = mid
        else:
            hi = mid
    return lo, hi


def relaxed_rod(mass, rule="transfer"):
    """Coupled equilibrium of a trapped wave, linear tension and spherical field.

    All lengths are in empty-radius units. The outer radius is 100. The proof
    brackets the stable branch for mass lengths through 1/20.
    """
    mass = rational(mass)
    if not 0 <= mass <= Q(1, 20):
        raise ValueError("The equilibrium certificate covers 0 <= mass <= 1/20")
    lo, hi = Q(0), Q(1, 16) if mass else Q(0)
    for _ in range(56 if mass else 0):
        u = (lo + hi) / 2
        f, a = rate(u, rule), active(u, rule)
        yl, yh = _radius_at_load(u, rule)
        lower = u * yl**2 / (f * a * (1 - yl / 100))
        upper = u * yh**2 / (f * a * (1 - yh / 100))
        if upper < mass:
            lo = u
        elif lower > mass:
            hi = u
        else:
            # The derivative of the mass with respect to load exceeds 1/2.
            width = 2 * (upper - lower)
            lo, hi = max(lo, u - width), min(hi, u + width)
            break
    yl, yh = _radius_at_load((lo + hi) / 2, rule)
    # |dy/du| < 2, using the distance from the middle to either endpoint.
    yl, yh = yl - (hi - lo), yh + (hi - lo)
    low_rate, high_rate = rate(hi, rule), rate(lo, rule)
    return dict(
        load=(lo, hi),
        radius=(yl, yh),
        clock=(low_rate, high_rate),
        internal_echo=(yl / high_rate, yh / low_rate),
    )


def shell_state(load, empty_radius, boundary, rule, support):
    """Choose a local load and solve exactly for the positive bare mass it supports."""
    u, r0, b = map(rational, (load, empty_radius, boundary))
    if not 0 < u < 2 or not 0 < r0 < b:
        raise ValueError("Use a running shell inside the replenishing boundary")
    f, draw = rate(u, rule), active(u, rule)
    if support == "echo rods":
        radius, radius_slope = r0 * f, -r0 * draw
    elif support == "fixed rods":
        radius, radius_slope = r0, Q(0)
    else:
        raise ValueError("Specify fixed rods or echo rods")
    conductance = shell(radius, b)
    dc_dr = (b / (b - radius)) ** 2
    reaction = -dc_dr * u**2 / 2
    exterior = conductance * u
    mass = (exterior - reaction * radius_slope) / draw
    if mass <= 0:
        raise ValueError("This state needs a nonpositive bare mass")
    return dict(
        radius=radius,
        rate=f,
        echo=2 * radius / f,
        mass=mass,
        exterior=exterior,
        work=mass * f + conductance * u**2 / 2,
        source_residual=exterior - mass * draw - reaction * radius_slope,
        radius_residual=dc_dr * u**2 / 2 + reaction,
    )


def binding_coefficient(rule, support):
    second_derivative = derivatives(Q(0), rule)[2]
    if support not in ("fixed rods", "echo rods"):
        raise ValueError("Specify fixed rods or echo rods")
    return 2 * second_derivative - 1 - int(support == "echo rods")


def lunar_predictions(reading):
    from .recoil.pair import current_strength
    measured = Q(reading["earth_minus_moon_mg_over_mi_1e13"])
    contrast = Q(reading["earth_minus_moon_binding_fraction"]) * 10**13
    stationary = binding_coefficient("transfer", "echo rods")
    predictions = {}
    for branch in ("relative", "external"):
        eta = stationary + 8 - 2 * current_strength(branch)
        value = eta * contrast
        predictions[branch] = dict(
            binding_coefficient=int(eta),
            prediction=float(value),
            residual=float(value - measured),
            minus_reference=float(value),
        )
    return predictions


def lunar_fall():
    (entry,) = rows(Path(__file__).parent / "data/lunar_fall.csv")
    observed = float(entry["earth_minus_moon_mg_over_mi_1e13"])
    sigma = float(entry["reported_sigma_1e13"])
    binding_difference = Q(entry["earth_minus_moon_binding_fraction"])
    alternatives = {}
    for rule in ("transfer", "two checks"):
        supports = {}
        for support in ("echo rods", "fixed rods"):
            coefficient = binding_coefficient(rule, support)
            prediction = float(coefficient * binding_difference * 10**13)
            supports[support] = dict(
                self_energy_coefficient=int(coefficient),
                prediction=prediction,
                residual=prediction - observed,
                minus_reference=prediction,
            )
        alternatives[rule] = supports
    prediction = alternatives["transfer"]["echo rods"]["prediction"]

    def score(value):
        return Score(
            [value],
            abs(value - observed) <= 3 * sigma,
            {"signed_error_units": (value - observed) / sigma},
        )

    record = paired_report(
        "earth-moon-differential-fall",
        entry["source"],
        "Within three published standard errors of the Earth-minus-Moon ratio.",
        "General relativity, universal free fall",
        "1e-13 in gravitational/inertial mass ratio",
        [
            Reading(
                "Earth minus Moon toward the Sun, March 1970 to July 2011",
                observed,
                sigma,
            )
        ],
        score(prediction),
        score(0.0),
        family="General relativity",
    )
    record.update(
        material_alternatives=alternatives,
        moving_contact=lunar_predictions(entry),
        normal_points=int(entry["normal_points"]),
        binding_fraction_difference=float(binding_difference),
        assumptions="Universal bare composition, echo-defined equilibrium lengths, total stationary energy as translational inertia, first order in fractional binding.",
    )
    return record
