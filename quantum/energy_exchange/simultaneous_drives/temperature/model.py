"""Return to equilibrium after an off-resonant microwave prepulse."""

from math import exp


def cool(initial, equilibrium, tau, wait):
    """Signed readout for one relaxing mode; wait and time constant have matching units."""
    if tau <= 0 or wait < 0:
        raise ValueError(
            "Cooling requires a positive time constant and a nonnegative delay"
        )
    return equilibrium + (initial - equilibrium) * exp(-wait / tau)


def minimum(function, lower, upper, grid=120):
    """Locate a one-dimensional global grid minimum and refine its local interval."""
    x = [lower + (upper - lower) * i / grid for i in range(grid + 1)]
    index = min(range(len(x)), key=lambda i: function(x[i]))
    a, b = x[max(0, index - 1)], x[min(grid, index + 1)]
    for _ in range(40):
        left, right = (2 * a + b) / 3, (a + 2 * b) / 3
        if function(left) <= function(right):
            b = right
        else:
            a = left
    return min((x[index], (a + b) / 2, lower, upper), key=function)


def frequency(thermometer, temp):
    from bisect import bisect_left

    temps, centers = thermometer
    if temp < temps[0] - 1e-8 or temp > temps[-1] + 1e-8:
        raise ValueError("Effective temperature exceeds measured thermometer range")
    i = max(1, min(len(temps) - 1, bisect_left(temps, temp)))
    fraction = (temp - temps[i - 1]) / (temps[i] - temps[i - 1])
    return centers[i - 1] + fraction * (centers[i] - centers[i - 1])


def energy(setting):
    return (setting / 318.6) ** 2 * (2000 / 248)


def shift(thermometer, bath, pulse_energy, gain, power=2):
    # C(T) proportional to T^(power-1), with the absorbed fraction folded into gain.
    effective = (bath**power + gain * pulse_energy) ** (1 / power)
    return frequency(thermometer, effective) - frequency(thermometer, bath)


def gain_for(thermometer, training, power):
    highest = thermometer[0][-1]
    max_gain = (highest**power - 200**power) / max(e for e, _, _ in training)

    def loss(gain):
        return sum(
            (shift(thermometer, 50, e, gain, power) - value) ** 2
            for e, value, _ in training
        )

    return minimum(loss, 0, max_gain, 300)


def recovery_fit(data):
    from math import log
    from statistics import mean

    origin = mean(y for _, y, _ in data)

    def fit(logtau):
        tau = exp(logtau)
        x = [exp(-t / tau) for t, _, _ in data]
        center = mean(x)
        slope = sum((v - center) * (row[1] - origin) for v, row in zip(x, data)) / sum(
            (v - center) ** 2 for v in x
        )
        base = origin - slope * center
        return (
            sum((base + slope * v - row[1]) ** 2 for v, row in zip(x, data)),
            base,
            slope,
        )

    logtau = minimum(lambda z: fit(z)[0], log(10), log(100000))
    _, base, slope = fit(logtau)
    return base, slope, exp(logtau)


def recovery_value(params, wait):
    base, amplitude, tau = params
    return cool(base + amplitude, base, tau, wait)


def connected_heating(thermometer, observed):
    """First hotter solution reached from 50 mK on the measured rising frequency branch."""
    temps, centers = thermometer
    base = frequency(thermometer, 50)
    if observed <= 0:
        return 50.0, observed < 0
    left, prior = 50.0, base
    for right, value in zip(temps, centers):
        if right <= 50:
            continue
        if value <= prior:
            break
        if value >= base + observed:
            return left + (right - left) * (base + observed - prior) / (
                value - prior
            ), False
        left, prior = right, value
    return left, True
