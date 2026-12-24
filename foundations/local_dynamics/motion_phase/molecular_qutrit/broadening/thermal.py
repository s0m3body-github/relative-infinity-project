"""Fit isolated thermal echo pathways before inspecting population targets."""

from io import BytesIO
from pathlib import Path
from zipfile import ZipFile
from hashlib import sha256
import numpy as np
from scipy.optimize import least_squares

HERE = Path(__file__).resolve().parent
PI_TIME = 0.750  # microseconds, spectrometer


def profiles():
    path = HERE / "FigureS2.zip"
    if (
        sha256(path.read_bytes()).hexdigest()
        != "142f32e855abe0a9e13ab68408c80d1c4670d4ea996999fc7ed10f2f912b539a"
    ):
        raise ValueError("Unexpected Fig. S2 archive")
    with ZipFile(path) as z:
        return [
            np.loadtxt(BytesIO(z.read("thermal_echoes_SI/" + n)), delimiter=",").T
            for n in ("0011_measurement.txt", "1122_experiment.txt")
        ]


def kernel(delta):
    """Refocused transverse pathway from square half and full pulses.

    Time starts at the end of the refocusing pulse, up to a fitted origin.
    K(-delta) = conjugate(K(delta)); K(0) = 1.
    """
    rabi = 0.5 / PI_TIME
    effective = np.hypot(rabi, delta)
    a, b = rabi / effective, delta / effective
    half = 0.5 * np.pi * effective / rabi
    return (a * np.sin(half)) ** 2 * a * (np.sin(half) - 1j * b * (1 - np.cos(half)))


def sensitivity():
    """Transition derivatives from the paper's twelve-state spin Hamiltonian (MHz)."""

    def spin(j):
        m = np.arange(-j, j + 1)
        up = np.diag(np.sqrt((j - m[:-1]) * (j + m[:-1] + 1)), k=-1)
        return (up + up.T) / 2, (up - up.T) / (2j), np.diag(m)

    e = spin(0.5)
    n = spin(2.5)
    hyper = sum(c * np.kron(a, b) for c, a, b in zip((-628, -628, -883), e, n))
    zeeman = 13996.24555 * 2.9 * np.kron(e[0], np.eye(6)) + 7.622593 * 0.2592 * np.kron(
        np.eye(2), n[0]
    )
    h = hyper + 0.2 * zeeman - 66 * np.kron(np.eye(2), n[2] @ n[2])
    energy, u = np.linalg.eigh(h)
    # Identify by overlap with the stated high-field x-basis labels.
    _, ex = np.linalg.eigh(e[0])
    _, nx = np.linalg.eigh(n[0])
    idx = [
        np.argmax(abs(u.T.conj() @ np.kron(ex[:, -1], nx[:, j])) ** 2)
        for j in (3, 2, 1)
    ]

    def gaps(op):
        return np.diff(np.diag(u.T.conj() @ op @ u).real[idx])

    return energy[idx][1:] - energy[idx][:-1], gaps(hyper), gaps(zeeman)


class Echo:
    def __init__(self, data):
        t, y = data
        self.t, self.y = t, y
        # The long positive-time region gives a receiver magnitude floor.
        self.floor = np.sqrt(np.mean(y[t > 4] ** 2))
        self.d = np.linspace(-6, 6, 2401)  # MHz, quadrature for the thermal profile
        self.phase = np.exp(2j * np.pi * t[:, None] * self.d)
        self.response = kernel(self.d)

    def signal(self, width, origin, amplitude, shape="gaussian", instant=False):
        if shape == "gaussian":
            density = np.exp(-0.5 * (self.d / width) ** 2)
        else:
            density = 1 / (1 + (self.d / width) ** 2)
        weight = density * np.exp(-2j * np.pi * self.d * origin)
        if not instant:
            weight *= self.response
        shape_at_t = (self.phase @ weight).real / density.sum()
        return np.hypot(amplitude * shape_at_t, self.floor)

    def fit(self, mode="gaussian", instant=False, mask=None):
        if mask is None:
            mask = abs(self.t) < 2.4

        def residual(p):
            return (self.signal(*p, mode, instant) - self.y)[mask]

        fit = least_squares(
            residual, (0.5, 0, 1.3), bounds=((0.03, -1, 0), (2.5, 1, 6))
        )
        return fit.x


def scan_centers():
    """Local Gaussian peaks plus independent background, Fig. S1a."""
    path = HERE / "FigureS1.zip"
    if (
        sha256(path.read_bytes()).hexdigest()
        != "cfa4df79be5c4c39e2d7cf1c29dc0130463cffd418a6a3ba89ef16576ab5f16b"
    ):
        raise ValueError("Unexpected Fig. S1 archive")
    with ZipFile(path) as z:
        (name,) = [n for n in z.namelist() if "Spectrum" in n]
        f, y = np.loadtxt(BytesIO(z.read(name)), delimiter=",").T
    values = []
    for carrier in (333.0, 359.9):
        x = f - carrier
        keep = abs(x) <= 4

        def residual(p):
            mu, sigma, height, floor = p
            return (
                floor + height * np.exp(-0.5 * ((x[keep] - mu) / sigma) ** 2) - y[keep]
            )

        res = least_squares(
            residual, (0, 0.6, 0.4, 0.02), bounds=((-1, 0.05, 0, 0), (1, 3, 1, 0.2))
        )
        values.append(res.x)
    return np.array(values)


def calibration():
    obs = [Echo(v) for v in profiles()]
    # Interleaved systematic split. Freeze timing, signal scale and width from even points.
    masks = [(abs(o.t) < 2.4) & (np.arange(len(o.t)) % 2 == 0) for o in obs]

    def heldout(o, p, mask, shape="gaussian", instant=False):
        target = (abs(o.t) < 2.4) & ~mask
        return np.mean((o.signal(*p, shape, instant)[target] - o.y[target]) ** 2) ** 0.5

    results = {}
    for name, shape, instant in (
        ("free", "gaussian", False),
        ("instant", "gaussian", True),
        ("lorentz", "lorentz", False),
    ):
        ps = [o.fit(shape, instant, m) for o, m in zip(obs, masks)]
        results[name] = (
            np.array(ps),
            [heldout(o, p, m, shape, instant) for o, p, m in zip(obs, ps, masks)],
        )
    gaps, hyper, field = sensitivity()
    for name, slopes in (("shared", hyper), ("field", field), ("published", hyper)):
        fixed = name == "published"

        def params(v):
            widths = abs(slopes) * (0.0015 if fixed else v[-1])
            return np.array([[widths[i], v[2 * i], v[2 * i + 1]] for i in range(2)])

        def residual(v):
            return np.concatenate(
                [(o.signal(*p) - o.y)[m] for o, p, m in zip(obs, params(v), masks)]
            )

        guess = [0.2, 1.5, 0.2, 1.5] + ([] if fixed else [0.5 / abs(slopes[0])])
        fit = least_squares(
            residual,
            guess,
            bounds=(
                [-1, 0, -1, 0] + ([] if fixed else [0.00001]),
                [1, 6, 1, 6] + ([] if fixed else [0.02]),
            ),
        )
        ps = params(fit.x)
        results[name] = (ps, [heldout(o, p, m) for o, p, m in zip(obs, ps, masks)])
    return results


def snapshot():
    fits = calibration()
    result = {"scan_offset_MHz": scan_centers()[:, 0].tolist()}
    for k, (params, err) in fits.items():
        result[k] = {
            "width_MHz": params[:, 0].tolist(),
            "origin_us": params[:, 1].tolist(),
            "test_rms": list(err),
        }
    return result


if __name__ == "__main__":
    import argparse, json

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path)
    opt = parser.parse_args()
    content = json.dumps(snapshot(), indent=2) + "\n"
    if opt.out:
        opt.out.write_text(content)
    else:
        print(content, end="")
