"""Continuum ring couplings and a deliberately uniform laboratory control."""
from math import sqrt

from .contracts import Emission


def uniform_lab(gamma: float) -> Emission:
    """Impose the dilated total rate, distributing it uniformly over lab solid angle."""
    return Emission(lambda mu: 1/gamma, 1/gamma, 1.0)


def comoving(gamma: float) -> Emission:
    beta = sqrt(1 - gamma**-2)
    # The common angular shell is y^3 / (1 - beta*mu), y = 1/(gamma*(1-beta*mu)).
    # The boosted interaction contributes two factors of (1 - beta*mu).
    def density(mu):
        return 1 / (gamma**3 * (1 - beta*mu)**2)

    return Emission(density, 1/gamma, 1.0)


def laboratory(gamma: float) -> Emission:
    beta = sqrt(1 - gamma**-2)

    def density(mu):
        return 1 / (gamma**5 * (1 - beta*mu)**4)

    d = 4*gamma - 1/gamma
    return Emission(density, d/3, -3*(4 + gamma**-2)/d**2)
