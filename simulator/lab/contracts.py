"""Values crossing the model, integrator, observer and scoring boundaries."""
from dataclasses import dataclass
from math import isfinite
from typing import Callable


@dataclass(frozen=True, slots=True)
class Beam:
    gamma: float
    gamma_error: float
    rest: float
    rest_error: float

    def __post_init__(self):
        if not (1 <= self.gamma < float("inf") and 0 < self.rest < float("inf")
                and 0 <= self.gamma_error < float("inf") and 0 <= self.rest_error < float("inf")):
            raise ValueError("Invalid independent calibration")


@dataclass(frozen=True, slots=True)
class Measurement:
    value: float
    stat: float
    systematic: float

    def __post_init__(self):
        if not isfinite(self.value) or not (0 <= self.stat < float("inf")
                                            and 0 <= self.systematic < float("inf")):
            raise ValueError("Invalid observation or error")


Integrand = Callable[[float], float]
Average = Callable[[Integrand, int], float]


@dataclass(frozen=True, slots=True)
class Emission:
    density: Integrand
    analytic_rate: float
    lifetime_factor_derivative: float


Coupling = Callable[[float], Emission]


@dataclass(frozen=True, slots=True)
class Lifetime:
    value: float
    calibration_error: float
    numerical_error: float
    linear_error: float = 0.0


@dataclass(frozen=True, slots=True)
class Score:
    signed: float
    scale: float
    margin: float
    passed: bool
