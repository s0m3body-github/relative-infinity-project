"""Independent two-pulse propagation and gated interference readout."""

import numpy as np
from scipy.integrate import simpson
from scipy.special import erf


def reading(pe, pl, theta, gamma, loss, beta, width, bias):
    """Return normalized interference for powers in W, times in ps and phases in radians."""
    if width < 0:
        raise ValueError("Gaussian standard deviation must be nonnegative")
    dt = 0.5
    dz = 0.1 / 128
    t = np.arange(-1024.0, 1024.0, dt)
    envelope = np.exp(-t**2 / 40000.0)
    field = (np.sqrt([pe, pl])[:, None] * envelope).astype(np.complex128)
    attenuation = loss * np.log(10.0) / 20

    def rate(a):
        # Each row travels independently. Only the time axis wraps.
        att = (
            2 * (np.roll(a, -3, axis=1) + np.roll(a, 3, axis=1))
            - 27 * (np.roll(a, -2, axis=1) + np.roll(a, 2, axis=1))
            + 270 * (np.roll(a, -1, axis=1) + np.roll(a, 1, axis=1))
            - 490 * a
        ) / (180 * dt**2)
        return (-attenuation + 1j * gamma * np.abs(a)**2) * a - 0.5j * beta * att

    for _ in range(128):
        k1 = rate(field)
        k2 = rate(field + (dz / 2) * k1)
        k3 = rate(field + (dz / 2) * k2)
        k4 = rate(field + dz * k3)
        field += (dz / 6) * (k1 + 2 * k2 + 2 * k3 + k4)

    early = field[0]
    late = field[1] * np.exp(1j * (theta + bias))
    signals = np.stack((2 * (late * early.conj()).real,
                        np.abs(early)**2 + np.abs(late)**2))

    if width == 0:
        samples = signals[:, np.abs(t) <= 25]
    else:
        # Integrate the normalized Gaussian over the receiver gate first.
        # Close the periodic grid for Simpson integration over all intervals.
        times = np.append(t, 1024.0)
        scale = np.sqrt(2.0) * width
        weight = (erf((25 - times) / scale) + erf((25 + times) / scale)) / 2
        samples = np.concatenate((signals, signals[:, :1]), axis=1) * weight
    numerator, denominator = simpson(samples, dx=dt, axis=1)
    return float(numerator / denominator)
