"""Upper limit on the forward hydrogen count under independent phase caps."""

from math import ceil
import numpy as np
from scipy.special import roots_legendre, spherical_jn
from quantum.electron_current.collision_light.readout import HARTREE_EV, SPIN_WEIGHTS
from .radial_inputs import ROOT
from .phase_transfer import basis, source
from .data import save, sha
from .interior_detector import encode
from .interior_intervals import decode
from .exit_phase import rotate
from .backward_ladder import score, values
from .g_return import jsonable, polarimeter


def screen(a, r):
    """Radius times the residual attraction, for hydrogen 2s or spherical 2p."""
    return np.exp(-r) * (
        1 + 0.75 * r + 0.25 * r**2 + r**3 / np.where(np.asarray(a) == 1, 8, 24)
    )


def phase(a, ell, k, order):
    """Independent finite quadrature control for the infinite-interval recurrence."""
    x, w = roots_legendre(order)
    r = 40 * (1 + x)
    return (
        2
        * k
        * np.sum(
            (w * 40 * r)
            * screen(np.asarray(a)[..., None], r)
            * spherical_jn(np.asarray(ell)[..., None], np.asarray(k)[..., None] * r)
            ** 2,
            axis=-1,
        )
    )


def arc_bound(base, coef, radii, n):
    if n < 3 or np.any(radii < 0):
        raise ValueError("Invalid directions or phase caps")
    g = np.exp(-2j * np.pi * np.arange(n) / n)
    result = ((base - coef.sum()) * g).real
    angles = np.angle(g[:, None] * coef)
    return max(
        result + np.cos(np.maximum(abs(angles) - radii, 0)) @ abs(coef)
    ) / np.cos(np.pi / n)


def laplace(a, k):
    """Bound 2 k times the screened radial integral for all ell from 0 to 113."""
    from flint import arb_series

    s = arb_series([1, 1], prec=4)
    z = 1 + s * s / (2 * k * k)
    q = [((z + 1) / (z - 1)).log() / 2]
    q.append(z * q[0] - 1)
    for ell in range(1, 113):
        q.append(((2 * ell + 1) * z * q[-1] - ell * q[-2]) / (ell + 1))
    # Coefficient j already divides the derivative by j!.
    return [
        (v[0] - 3 * v[1] / 4 + v[2] / 2 - 6 * v[3] / (8 if a == 1 else 24)) / k
        for v in q
    ]


def angular_upper(base, coeff, radii, directions):
    from flint import acb, arb

    constant = acb(complex(base))
    pieces = []
    for c, r in zip(coeff, radii, strict=True):
        if not c:
            continue
        v = acb(complex(c))
        constant -= v
        size = abs(v)
        if not r < arb.pi():
            pieces.append((size, None, None, None))
        else:
            sin, cos = r.sin_cos()
            pieces.append((size, v, cos, sin))
    best = arb(0)
    for u in directions:
        total = (constant * u).real
        for size, v, cos, sin in pieces:
            if v is None:
                total += size
                continue
            p = v * u
            # Outside the allowed arc the closest endpoint maximizes the projection.
            total += p.real * cos + abs(p.imag) * sin if p.real < size * cos else size
        best = best.max(total)
    return best / (arb.pi() / len(directions)).cos()


def verify(record, multiplier, n=256):
    from flint import arb, acb, ctx

    if n < 3 or multiplier < 0:
        raise ValueError("Invalid directions or strength")
    with ctx.workprec(384):
        speed = list(map(arb, record["speed"]))
        inc = (2 * arb(54.4) / arb(HARTREE_EV)).sqrt()
        caps = {a: laplace(a, inc * speed[a]) for a in (1, 2)}
        radii = [
            caps[a][ell] * multiplier + arb("1e-7")
            for j, a, ell, spin in record["names"]
        ]
        directions = [acb(0, 2 * arb.pi() * i / n).exp() for i in range(n)]
        base = decode(record["amplitude"])
        basis_values = decode(record["columns"])
        total = arb(0)
        for i in (1, 2, 3):
            for spin, weight in enumerate(SPIN_WEIGHTS):
                top = angular_upper(
                    base[i, spin], basis_values[i, spin], radii, directions
                )
                # Independent complex amplitude slack at the detector.
                total += (
                    speed[i]
                    * arb(weight)
                    * (2 if i == 3 else 1)
                    * (top + arb("1e-5")) ** 2
                )
        upper = ceil(float(total.upper()) * 10**6 + 1) / 10**6
        if not total < arb(upper):
            raise ArithmeticError("Unresolved upper bound")
        return upper


def summarize(path, key):
    from flint import arb, ctx

    d = source(path)[key]
    b = basis(path, key, 112)
    i = b.angles.index(10)
    a0 = b.base[i]
    columns = b.basis.reshape(*b.base.shape, -1)[i]
    _, a, ell, _ = np.array(b.names).T
    k = np.sqrt(2 * 54.4 / HARTREE_EV) * b.speed[i, a]
    z = phase(a, ell, k, 320)
    with ctx.workprec(384):
        caps = {
            label: laplace(
                label, (2 * arb(54.4) / arb(HARTREE_EV)).sqrt() * arb(b.speed[i, label])
            )
            for label in (1, 2)
        }
        actual = np.array(
            [float(caps[label][l]) for label, l in zip(a, ell, strict=True)]
        )
    delta = max(abs(z - actual))
    if delta > 1e-10:
        raise ArithmeticError("Independent radial quadrature disagrees with recurrence")
    record = dict(
        speed=b.speed[i].tolist(),
        names=b.names,
        amplitude=encode(a0),
        columns=encode(columns),
        quadrature_error=delta,
    )
    record["bounds"] = {str(scale): verify(record, scale) for scale in (1, 2)}
    record["direct"] = {}
    for sign in (-1, 0, 1):
        wave = rotate(d["run"], 54.4, b.names, sign * actual)
        angles, y = values(wave, 54.4, d["rows"])
        record["direct"][str(sign)] = dict(
            at_10=angles[10],
            at_140=angles[140],
            raw=polarimeter(wave),
            **score(y, d["rows"], list(range(len(y))))
        )
    return record


if __name__ == "__main__":
    path = ROOT / "inputs.json"
    records = {}
    for target in ("34", "36", "12", "g2"):
        r = records[target] = summarize(path, target + "-54.4")
        print(target, r["bounds"], r["quadrature_error"], flush=True)
    save(ROOT / "screened.json", jsonable(dict(inputs=sha(path), targets=records)))
