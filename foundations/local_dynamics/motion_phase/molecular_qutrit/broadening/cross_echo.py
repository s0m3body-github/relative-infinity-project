"""Echo on 1-2 after a single selective pulse on 0-1, Fig. 2c."""

from io import BytesIO
from hashlib import sha256
from zipfile import ZipFile
import numpy as np
from scipy.optimize import least_squares
from .thermal import HERE, kernel


def trace(label="1122"):
    path = HERE / "Figure2_panelc.zip"
    if (
        sha256(path.read_bytes()).hexdigest()
        != "0172ebf9b239997b5de41cde646d1b244932098decaf4291f1c88c5bc8e7bfa3"
    ):
        raise ValueError("Unexpected Fig. 2c archive")
    with ZipFile(path) as z:

        def channel(iq):
            (name,) = [k for k in z.namelist() if f"/{label} - {iq}_data.txt" in k]
            return np.loadtxt(BytesIO(z.read(name)), delimiter=",").T

        t, re = channel("real")
        tt, im = channel("imag")
        np.testing.assert_equal(t, tt)
        return t * 1e6, re + 1j * im


def selection(d):
    rabi = 0.5 / 0.360
    f = np.hypot(rabi, d)
    return (rabi / f * np.sin(np.pi * 0.180 * f)) ** 2


def score(width, center, r, component="magnitude"):
    t, data = trace()
    data -= data[t > 6].mean()
    noise = np.mean(abs(data[t > 6]) ** 2) ** 0.5
    scale = abs(data).max()
    data /= scale
    x = np.linspace(-7, 7, 801)
    y = np.linspace(-7, 7, 151)
    weights = np.exp(-y * y / 2)
    weights /= weights.sum()
    d = center[1] + width[1] * x
    d01 = center[0] + width[0] * (r * x[:, None] + np.sqrt(1 - r * r) * y)
    profile = kernel(d) * np.exp(-x * x / 2) * (selection(d01) @ weights)
    train = (t <= 5) & (np.arange(len(t)) % 2 == 0)
    test = (t <= 5) & ~train
    phase = np.exp(2j * np.pi * t[:, None] * d)

    def model(params):
        signal = phase @ (profile * np.exp(-2j * np.pi * d * params[0]))
        signal /= abs(profile).sum()
        if component == "magnitude":
            return np.hypot(params[1] * abs(signal), noise / scale)
        if component == "conjugate":
            signal = signal.conj()
        return (params[1] + 1j * params[2]) * signal

    ydata = abs(data) if component == "magnitude" else data

    def objective(p):
        return np.ascontiguousarray((model(p) - ydata)[train]).view(float)

    if component == "magnitude":
        initial = [2.7, 1.0]
        bounds = ([1, 0], [4, 5])
    else:
        initial = [2.7, -1.0, -0.3]
        bounds = ([1, -5, -5], [4, 5, 5])
    params = least_squares(objective, initial, bounds=bounds).x
    pred = model(params)
    return float(np.mean(abs((pred - ydata)[test]) ** 2) ** 0.5), params, t, ydata, pred


if __name__ == "__main__":
    from .thermal import calibration, scan_centers

    fits = calibration()
    center = scan_centers()[:, 0]
    for name, r in (
        ("shared", 1),
        ("free", 1),
        ("free", 0.5),
        ("free", 0),
        ("free", -0.5),
        ("free", -1),
    ):
        print(
            name,
            r,
            [
                score(fits[name][0][:, 0], center, r, v)[0]
                for v in ("magnitude", "complex", "conjugate")
            ],
        )
