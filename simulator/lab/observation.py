"""An external laboratory lifetime reduction. No fitted target enters prediction."""
from math import hypot, isfinite, ulp

from .contracts import Average, Beam, Coupling, Lifetime, Measurement, Score


def lifetime(beam: Beam, law: Coupling, integrate: Average) -> Lifetime:
    emission = law(beam.gamma)
    coarse, fine = (integrate(emission.density, n) for n in (1024, 2048))
    if not all(isfinite(x) and x > 0 for x in (coarse, fine, emission.analytic_rate)):
        raise ArithmeticError("Invalid emission rate")
    discrepancy = max(abs(fine - coarse), abs(fine - emission.analytic_rate), 8*ulp(fine))
    if discrepancy > 1e-9 * fine:
        raise ArithmeticError("Unresolved angular integral")
    rest = beam.rest_error/fine
    speed = beam.rest * beam.gamma_error * abs(emission.lifetime_factor_derivative)
    # Numerical allowance covers the lifetime and twice the change of its rest-error term.
    allowance = (beam.rest + 2*beam.rest_error) * discrepancy / (fine*(fine - discrepancy))
    return Lifetime(beam.rest/fine, hypot(rest, speed), allowance, rest + speed)


def score(target: Measurement, predicted: Lifetime) -> Score:
    signed = predicted.value - target.value
    scale = hypot(target.stat, target.systematic, predicted.calibration_error)
    margin = 2*scale - abs(signed)
    if (not isfinite(margin) or not 0 <= predicted.calibration_error < float("inf")
            or not 0 <= predicted.numerical_error < float("inf")
            or (predicted.numerical_error and abs(margin) <= predicted.numerical_error)):
        raise ArithmeticError("Unresolved lifetime decision")
    return Score(signed, scale, margin, margin >= 0)
