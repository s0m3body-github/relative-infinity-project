"""An external laboratory lifetime reduction. No fitted target enters prediction."""
from math import hypot, isfinite, ulp

from .contracts import Average, Beam, Coupling, Emission, Lifetime, Measurement, Score


def hemispheres(emission: Emission, integrate: Average, sign: int) -> dict:
    """Integrate disjoint halves in a fixed lab frame. Reverse the beam, never the labels."""
    if sign not in (-1, 1):
        raise ValueError("Beam direction must be +1 or -1")

    def density(mu):
        value = emission.density(sign*mu)
        if not isfinite(value) or value < 0:
            raise ArithmeticError("Invalid angular density")
        return value

    levels = []
    for panels in (1024, 2048):
        rate = integrate(density, panels)
        if not (0 < rate < float("inf") and 0 < emission.analytic_rate < float("inf")):
            raise ArithmeticError("Invalid total rate")
        fractions = [integrate(lambda x: density(side*(x+1)/2), panels)/(2*rate)
                     for side in (1, -1)]
        if not (all(0 <= f <= 1 for f in fractions) and abs(sum(fractions)-1) <= 1e-9
                and abs(rate/emission.analytic_rate-1) <= 1e-9):
            raise ArithmeticError("Unresolved angular partition")
        levels.append(dict(rate=rate, positive=fractions[0], negative=fractions[1]))
    lo, hi = levels
    change = max(abs(hi["rate"]/lo["rate"]-1), abs(hi["positive"]-lo["positive"]),
                 abs(hi["negative"]-lo["negative"]))
    if change > 1e-9:
        raise ArithmeticError("Unresolved angular refinement")
    return dict(**hi, coarse=lo, change=change)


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
