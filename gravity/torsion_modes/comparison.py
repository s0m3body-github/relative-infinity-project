"""Use the published copper free/servo offset to predict the sapphire contrast."""

import json
from math import sqrt
from statistics import mean

# Schlamminger et al., Tables 16 and 18, in order Cu servo, Cu free, Sa servo, Sa free.
# G values in 10^-11 m^3 kg^-1 s^-2. G_UNIT only sets a common ppm reporting unit.
VALUES = (6.673642, 6.674021, 6.672637, 6.673636)
G_UNIT = 6.67430
RELATIVE_PPM = (23.2, 30.3, 37.5, 93.9)
CORRELATION = (
    (1.0, 0.42, 0.38, 0.12),
    (0.42, 1.0, 0.23, 0.23),
    (0.38, 0.23, 1.0, 0.25),
    (0.12, 0.23, 0.25, 1.0),
)
# Tables 2 and 15. Equal-weight copper azimuths. Common test masses cancel.
COPPER_MASS, SAPPHIRE_MASS = 11191.68, 5015.60
COPPER_GEOMETRY = ((0.485637, 213.9642), (0.485467, 213.9817), (0.485464, 213.9822))
SAPPHIRE_GEOMETRY = (0.485613, 213.9680)


def torque_ratio():
    gamma, radius = SAPPHIRE_GEOMETRY
    return (
        COPPER_MASS
        * mean(g / r for g, r in COPPER_GEOMETRY)
        / (SAPPHIRE_MASS * gamma / radius)
    )


def predictions(values, ratio):
    """Predicted sapphire free minus servo and its derivatives in the four controls."""
    cu_servo, cu_free, sa_servo, _ = values
    gain = cu_free / cu_servo - 1
    return {
        "common static gravity": (0.0, [0.0, 0.0, 0.0, 0.0]),
        "additive torque": (ratio * (cu_free - cu_servo), [-ratio, ratio, 0.0, 0.0]),
        "fractional gain": (
            sa_servo * gain,
            [-sa_servo * cu_free / cu_servo**2, sa_servo / cu_servo, gain, 0.0],
        ),
    }


def error_ppm(gradient):
    # The published diagonal errors are relative to each measurement.
    scaled = [
        g * v * u / G_UNIT
        for g, v, u in zip(gradient, VALUES, RELATIVE_PPM, strict=True)
    ]
    return sqrt(
        sum(
            a * b * CORRELATION[i][j]
            for i, a in enumerate(scaled)
            for j, b in enumerate(scaled)
        )
    )


def results():
    unit = 1e6 / G_UNIT
    copper = [-1.0, 1.0, 0.0, 0.0]
    sapphire = [0.0, 0.0, -1.0, 1.0]
    ratio = torque_ratio()
    result = {"torque_per_G_ratio_Cu_over_Sa": ratio}
    for label, gradient in (("copper", copper), ("sapphire", sapphire)):
        delta = sum(a * b for a, b in zip(gradient, VALUES, strict=True))
        result[label] = {
            "free_minus_servo_ppm": unit * delta,
            "standard_error_ppm": error_ppm(gradient),
        }
    transfers = {}
    for model, (predicted, gradient) in predictions(VALUES, ratio).items():
        residual_gradient = [a - b for a, b in zip(gradient, sapphire, strict=True)]
        transfers[model] = {
            "predicted_sapphire_ppm": unit * predicted,
            "predicted_minus_observed_ppm": unit * predicted
            - result["sapphire"]["free_minus_servo_ppm"],
            "residual_error_ppm": error_ppm(residual_gradient),
        }
    return {**result, "transfers": transfers}


if __name__ == "__main__":
    print(json.dumps(results(), indent=2))
