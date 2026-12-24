"""Lossless links between the stored radial pair packets. Atomic units."""

from functools import cache
from itertools import product
from typing import NamedTuple

import numpy as np

from quantum.electron_current.collision_light.readout import HARTREE_EV

from . import approach_laws as previous

C = 137.035999206
R = np.array(previous.approach.CENTERS)
ANGULAR = ("scalar", "aligned", "opposed")
SPIN = ("shared", "singlet", "triplet")
SLOW = (0, 1, 4, 16, 64)


class Law(NamedTuple):
    mode: str
    scale: float
    slow: int
    sign: int
    angular: str
    spin: str


def design():
    laws = []
    for scale, angular, spin in product((0, 2, 4, 8), ANGULAR, SPIN):
        for mode in ("core", "overlap", "current"):
            laws.append(Law(mode, scale, 0, 1, angular, spin))
        for mode, sign, slow in product(
            ("bridge", "core-chain", "outer-chain"), (1, -1), SLOW
        ):
            laws.append(Law(mode, scale, slow, sign, angular, spin))
        for slow in SLOW[1:]:
            laws.append(Law("store", scale, slow, 1, angular, spin))
    return laws


def line(x):
    """Fixed-end dynamic stiffness for u'' + x^2 u = 0 on [0,1]."""
    if x == 0:
        return np.array([[1.0, -1.0], [-1.0, 1.0]])
    if not np.isfinite(x) or abs(np.sinc(x / np.pi)) < 1e-10:
        raise ValueError("Unresolved connector resonance")
    c = np.cos(x)
    return np.array([[c, -1.0], [-1.0, c]]) / np.sinc(x / np.pi)


def radial(law, e):
    """Reference limit 1/r. Nonzero scale multiplies it by a smooth cutoff."""
    mode = law.mode
    if law.slow not in SLOW or e <= 0 or law.sign not in (1, -1) or law.scale < 0:
        raise ValueError("Invalid preparation")
    k = np.zeros((12, 12))

    def weight(r):
        return 1 / r if not law.scale else 1 / (r * (1 + (r / law.scale) ** 2))

    omega = e / HARTREE_EV
    for i, r in enumerate(R):
        if mode in ("core", "overlap", "store"):
            v = weight(r)
            if mode == "store":
                # Free far end with a return path of twice the one-way length.
                x = omega * law.slow * (r - 1) / C
                if abs(np.cos(x)) < 1e-10:
                    raise ValueError("Unresolved free-end resonance")
                v *= -x * np.tan(x)
            idx = i if mode == "core" else i + 6
            k[idx, idx] = v
        elif mode == "bridge":
            ids = [i, i + 6]
            length = r - 1
            w = weight(r)
        elif mode in ("core-chain", "outer-chain", "current"):
            if i == 0:
                continue
            mid = (r + R[i - 1]) / 2
            w = weight(mid)
            dr = r - R[i - 1]
            if mode == "current":
                # Product of the two imaginary, antisymmetric link generators.
                # Coordinates are branch and radial index on the packet graph.
                ids = [i - 1, i, 6 + i - 1, 6 + i]
                d = np.array([[0, 1], [-1, 0]])
                k[np.ix_(ids, ids)] -= w * np.kron(d, d) / (4 * (mid - 1) * dr)
                continue
            offset = 0 if mode == "core-chain" else 6
            ids = [i - 1 + offset, i + offset]
            length = dr if not offset else np.sqrt(2) * dr
        else:
            raise ValueError(mode)
        if mode in ("bridge", "core-chain", "outer-chain"):
            ends = np.array([1.0, law.sign])
            k[np.ix_(ids, ids)] += (
                w / 2 * np.outer(ends, ends) * line(omega * length * law.slow / C)
            )
    return k


@cache
def branch(j, angular):
    # Reuse the parity-conserving angular elements of the previous control.
    d = previous.kernel(j, "core-dipole")[0, :3, :3] * R[0]
    d = (d + d.T) / 2
    return {
        "scalar": np.eye(3),
        "dipole": d,
        "aligned": np.eye(3) + d,
        "opposed": np.eye(3) - d,
    }[angular]


def kernel(law, j, e):
    return operator(law, j, radial(law, e))


def operator(law, j, profile):
    v = np.kron(profile, branch(j, law.angular))
    spins = {"shared": (1, 1), "singlet": (1, 0), "triplet": (0, 1)}[law.spin]
    return np.stack([s * v for s in spins])


def response(packet, k, strengths):
    """Solve only on active packet coordinates. All open exits are retained."""
    active = np.flatnonzero(np.any(k != 0, axis=(0, 1)))
    if not len(active):
        return np.zeros((len(strengths), *packet["outgoing"].shape[:2]), complex)
    sub = {
        "green": packet["green"][:, active][:, :, active],
        "outgoing": packet["outgoing"][:, :, active],
        "incident": packet["incident"][:, active],
    }
    return previous.response(sub, k[:, active][:, :, active], strengths)
