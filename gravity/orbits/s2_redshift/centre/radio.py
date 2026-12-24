"""Calibrated Stokes I data and the conditional static transfer to the VLBI baselines."""

import csv, gzip, hashlib, json
from itertools import product
from pathlib import Path
from types import SimpleNamespace
import numpy as np
from scipy.special import roots_legendre, j0, j1
from . import dynamics as d

DATA = Path(__file__).parent / "data"
INDEX = json.loads((DATA / "eht.json").read_text())
TRAIN = "096-lo-hops"
HOLD = "097-lo-hops"
RAD = np.pi / (180 * 3600 * 1.0e6)
PROFILES = list(
    product(
        (2.5, 3.0, 3.5, 4.0, 5.0, 6.0, 8.0, 10.0, 12.0),
        (0.12, 0.25, 0.45, 0.65),
        (-0.5, 0.5, 1.5),
    )
)
ASYM = [(0.0, 0)] + list(product((0.35, 0.7), range(0, 360, 45)))


def archive(key):
    raw = gzip.decompress((DATA / (key + ".csv.gz")).read_bytes())
    if hashlib.sha256(raw).hexdigest() != INDEX[key]["sha256"]:
        raise ValueError("Wrong EHT release")
    header, columns, *rows = raw.decode("ascii").splitlines()
    nu = float(header.split("FREQ:")[1][:-3])
    if len(rows) != INDEX[key]["rows"] or not columns.endswith("Isigma(Jy)"):
        raise ValueError("Wrong data format")
    time, t1, t2, u, v, amp, phase, sigma = zip(*csv.reader(rows))
    time, u, v, amp, phase, sigma = [
        np.asarray(z, float) for z in (time, u, v, amp, phase, sigma)
    ]
    if not np.all(np.isfinite([time, u, v, amp, phase, sigma])) or np.min(sigma) <= 0:
        raise ValueError("Invalid data")
    z = amp * np.exp(1j * np.deg2rad(phase))
    # Stable temporal grouping per station pair, no selection on strength.
    pairs = [f"{a}-{b}" for a, b in zip(t1, t2)]
    keys = [f"{int(np.floor(t*12)):03d}/{pair}" for t, pair in zip(time, pairs)]
    bins, inv, count = np.unique(keys, return_inverse=True, return_counts=True)
    order = np.argsort(inv, kind="stable")
    starts = np.r_[0, np.cumsum(count)[:-1]]

    def mean(x):
        return np.add.reduceat(x[..., order], starts, axis=-1) / count

    P = amp**2 - 2 * sigma**2
    return SimpleNamespace(
        time=time,
        t1=t1,
        t2=t2,
        u=u,
        v=v,
        freq=nu,
        z=z,
        sigma=sigma,
        P=P,
        labels=bins.tolist(),
        mean=mean,
        observed=mean(P),
        count=count,
        thermal=np.sqrt(mean(4 * sigma**2 * (np.maximum(P, 0) + sigma**2)) / count),
    )


def screen(y, scale):
    angle = np.deg2rad(81.9)
    major = y.u * np.sin(angle) + y.v * np.cos(angle)
    minor = y.u * np.cos(angle) - y.v * np.sin(angle)
    mas = 1000 * RAD * scale * (29.9792458 / y.freq) ** 2
    return np.exp(
        -np.pi**2
        / (4 * np.log(2))
        * mas**2
        * ((1.38 * major) ** 2 + (0.703 * minor) ** 2)
    )


def triples(y):
    # AA -> AZ -> LM and AA -> LM use a common timestamp and fixed orientation.
    obs = {(t, a, b): i for i, (t, a, b) in enumerate(zip(y.time, y.t1, y.t2))}
    wanted = (("AA", "AZ"), ("AZ", "LM"), ("AA", "LM"))
    ix = [[obs.get((t, a, b), -1) for a, b in wanted] for t in sorted(set(y.time))]
    rows = np.asarray(ix)
    return rows[(rows >= 0).all(axis=1)].T


def brightness(law, n):
    """Piecewise quadrature of optically thin rays in units of q=GM/c²."""
    rc, bc = d.critical(law)

    def optical(r):
        f, h, *_ = d.local(law, 1 / r)
        return r * h / f

    # Regularize the logarithmic feature on either side of the critical curve.
    def quad(size):
        x, w = roots_legendre(size)
        return (x + 1) * 0.5, w * 0.5

    x, w = quad(n)
    xmax = 48.0
    width = optical(xmax) - bc
    b = np.r_[bc * (1 - x * x), bc + width * x * x]
    area = b * np.r_[2 * bc * x * w, 2 * width * x * w]
    lower = np.full(n, rc)
    upper = np.full(n, xmax)
    for _ in range(56):
        mid = (lower + upper) / 2
        mask = optical(mid) < b[n:]
        lower = np.where(mask, mid, lower)
        upper = np.where(mask, upper, mid)
    # A captured ray crosses the emitting shell once. A turning ray crosses twice.
    t, weight = quad(n // 2)
    start = np.r_[np.full(2 * n, rc), upper]
    end = np.r_[np.full(n, 0.7 * rc), np.full(2 * n, xmax)]
    span = np.log(end / start)[:, None]
    r = start[:, None] * np.exp(span * t**2)
    f, h, *_ = d.local(law, 1 / r)
    R = h * r
    impact = np.r_[b[:n], b]
    mu2 = 1 - (impact[:, None] * f / R) ** 2
    if mu2.min() < -1e-12:
        raise ArithmeticError("Forbidden optical path")
    path = 2 * abs(span) * t * r * weight * h / np.sqrt(np.maximum(mu2, 1.0e-16))
    path *= np.exp(-((R / 25) ** 4))
    library = []
    for peak, spread, slope in PROFILES:
        I = (
            path * f ** (3 + slope) * np.exp(-0.5 * (np.log(R / peak) / spread) ** 2)
        ).sum(axis=1)
        ring = area * np.r_[I[:n] + I[n : 2 * n], 2 * I[2 * n :]]
        library.append(ring / ring.sum())
    return b, np.array(library)


def transform(b, weights, k):
    arg = np.outer(b, k)
    return weights @ j0(arg), weights @ j1(arg)
