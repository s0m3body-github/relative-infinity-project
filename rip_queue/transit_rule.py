"""Hydrogen return with a finite contact time and explicit released power."""

from functools import lru_cache
import numpy as np
from . import geometry_paths as gp

fm = gp.fm
rp = gp.rp
C = gp.C

RULES = (
    "coherent",
    "contact",
    "four",
    "phase",
    "spread",
    "light",
    "escape",
    "free-delay",
    "free-spread",
    "cell",
    "half-cell",
    "quarter-cell",
    "cell-gauss",
    "cell-time",
)


def wait(y, h):
    """Amplitude in the original record after h exponential waiting stages."""
    if h not in (1, 2, 4):
        raise ValueError(h)
    v = np.asarray(y) / h
    return np.exp(-0.5 * h * np.log1p(v * v)), h * np.arctan(v)


def binwidth(levels):
    """Midpoint continuum cells per l, truncated at zero and extrapolated at the top."""
    z = np.zeros(len(levels))
    for ell in np.unique(levels[:, 0]):
        use = np.flatnonzero((levels[:, 0] == ell) & (levels[:, 2] > 0))
        use = use[np.argsort(levels[use, 2])]
        if not len(use):
            continue
        e = levels[use, 2]
        edge = e[-1] + (e[-1] - e[-2]) / 2 if len(e) > 1 else 2 * e[0]
        if np.any(np.diff(e) <= 0):
            raise ValueError("Degenerate energies")
        z[use] = np.diff(np.r_[0.0, (e[1:] + e[:-1]) / 2, edge])
    return z


@lru_cache(maxsize=320)
def width(shape):
    return float(np.sqrt(gp.variance(shape)))


def factors(p, eps, bin_size, length, sigma, keys):
    """One-way transfer. p is outgoing momentum, eps is residual orbital energy."""
    p, eps, bin_size, length = np.broadcast_arrays(p, eps, bin_size, length)
    v = fm.speed(p)
    kinetic = p * p / (1 + np.sqrt(1 + (p / C) ** 2))
    t = 1 / np.where(v > 0, v, 1.0)
    positive = np.maximum(eps, 0)
    free = fm.speed(np.sqrt(positive * (2 + positive / C**2)))
    contact = kinetic * sigma * t
    cell = bin_size * length * t / np.sqrt(12.0)
    zero = np.zeros_like(contact)
    samples = []
    for key in keys:
        if key == "coherent":
            q, z = 1 + zero, zero
        elif key in ("contact", "four", "phase", "spread", "light"):
            q, z = wait(
                contact if key != "light" else kinetic * sigma / C,
                4 if key == "four" else 1,
            )
            if key == "phase":
                q = 1 + zero
            if key == "spread":
                z = zero
        elif key in ("free-delay", "free-spread"):
            q, z = wait(positive * sigma * t, 1)
            if key == "free-spread":
                z = zero
        elif key == "escape":
            q, z = np.exp(-0.5 * length * t * free / sigma), zero
        elif key in ("cell", "half-cell", "quarter-cell", "cell-gauss", "cell-time"):
            if key == "cell-gauss":
                q, z = np.exp(-0.5 * cell**2), zero
            elif key == "cell-time":
                q, z = np.exp(-0.5 * cell), zero
            else:
                scale = {"cell": 1.0, "half-cell": 0.5, "quarter-cell": 0.25}[key]
                v0 = np.sinc(cell * np.sqrt(3) * scale / np.pi)
                q, z = abs(v0), np.where(v0 < 0, np.pi, 0.0)
        else:
            raise ValueError(key)
        samples.append((q, z))
    return np.stack([s[0] for s in samples]), np.stack([s[1] for s in samples])


def solve(b, a, phi, u, q):
    """Stable rank-one elimination, including the case q=1 on some channels."""
    if np.any((q < 0) | (q > 1)) or not np.isfinite(q).all():
        raise ValueError("Invalid coherent survival")
    if np.all(q == 1):
        v = rp.return_delta(b, a, phi, u)
        return v, np.zeros_like(v.real)
    r = (1 - a) / (1 + a)
    t = 2 * np.sqrt(a) / (1 + a)
    c, s = np.cos(phi), np.sin(phi)
    d = q * (c + 1j * s)
    loss = (1 - q) * (1 + q)
    den = (loss + 2 * a * q * q / (1 + a)) + 2 * r * q * q * s * (s - 1j * c)
    den = np.where((a == 0) & (q == 1), 1.0, den)
    v = d * u
    h = 1 + 2 * (r * v * v / den).sum(axis=-1, keepdims=True)
    dot = (v * t * b / den).sum(axis=-1, keepdims=True) / h
    near = (t * b - 2 * r * v * dot) / den
    far = d * near - 2 * u * dot
    delta = -2 * a / (1 + a) * b - t * d * far
    release = loss * (abs(near) ** 2 + abs(far) ** 2)
    return delta, release


def orbital(d, p):
    eps = np.zeros_like(p.wave[1])
    cell = np.zeros_like(eps)
    for h, w in enumerate(d.packets.values()):
        idx = w["labels"][:, 0]
        eps[h, :, : len(idx)] = w["orbitals"][idx, 2]
        cell[h, :, : len(idx)] = binwidth(w["orbitals"])[idx]
    return eps, cell


def detector(d, p, z, release, spin):
    if spin:
        active = ((abs(p.b + z) ** 2 + release) * d.active).sum(axis=-1)
        if d.key == (36, 147):
            active += d.raw[1:17] - (abs(p.b) ** 2 * d.active).sum(axis=-1)
        pair = d.weights @ d.raw + np.einsum(
            "j,bjs->bs", d.weights[1:17], active - d.raw[1:17]
        )
        fm.spin.asymmetry(pair)
        return pair
    p.power = abs(p.u) ** 2
    p.cross = p.u[:, :, 2] * p.u[:, :, 1].conj()

    def pick(v):
        return np.take_along_axis(v, p.ix[None], axis=-1)

    y = p.counts(pick(z), pick(release))
    if d.beam:
        return y
    y = y[..., 0]
    if d.e != 100:
        return y
    elastic = fm.spin.elastic(d, z)
    cols = np.array(
        [dict(d.mapping[j])[p.ix[h, 0, 0]][:, 0, :] for h, j in enumerate(d.packets)]
    )
    ix = np.array(
        [
            np.flatnonzero((w["labels"] == (w["visible"][0], j)).all(axis=1)).item()
            for j, w in d.packets.items()
        ]
    )
    var = np.take_along_axis(release, ix[None, :, None, None], axis=-1)[..., 0]
    extra = np.einsum("bjs,jas,s->ba", var, abs(cols) ** 2, gp.ds.WEIGHT)
    elastic += (extra * d.d.speed[:, 1] * d.d.speed[:, 0])[:, d.d.ix[0][25:]]
    return np.column_stack((y, elastic))


def evaluate(d, shape, laws, rates, x, keys, spin=False):
    p = rp.Profile(d, shape)
    if not np.all(rp.RESOLVED[laws] | (rates == 0)):
        raise ValueError("Only resolved exit momenta")
    a, phase, u = p.inputs(laws, rates)
    L = shape.radius * np.where(rp.ARC[laws], np.pi, 1.0)[:, None, None, None]
    mom = p.wave[1] / shape.radius
    eps, cell = orbital(d, p)
    z = []
    worst = 0.0
    for offset in x:
        q, shift = factors(
            mom[None], eps[None], cell[None], L * (1 + offset), width(shape), keys
        )
        phase1 = phase + offset * L * mom
        v, rel = solve(p.b, a, phase1 + shift, u, q)
        error = float(abs((abs(p.b + v) ** 2 + rel).sum(axis=-1) - 1.0).max())
        if not error < 1e-8:
            raise ArithmeticError("Exit flux mismatch")
        worst = max(worst, error)
        values = detector(
            d, p, v.reshape(-1, *p.b.shape), rel.reshape(-1, *p.b.shape), spin
        )
        z.append(values.reshape(len(keys), len(laws), *values.shape[1:]))
    return np.stack(z, axis=2), worst
