"""Restrict a 54.4 eV inverse calculation to a known subset of open channels."""

from itertools import product
from functools import lru_cache
import sys
import json
import numpy as np
from scipy.linalg import null_space
from . import excitation_inverse as inv
from . import radial_inputs, radial_phase as rp
from .relative_motion import ROOT
from .data import save, sha

INPUT = radial_inputs.ROOT / "inputs.json"
LEDGER = ROOT / "channels.json"


def pay(z, mask, cost):
    pool = float(np.sum(abs(z[mask]) ** 2))
    if pool <= 0 or cost > pool:
        raise ValueError("Cannot pay from these channels")
    new = z.copy()
    new[mask] *= np.sqrt(1 - cost / pool)
    return new


def complete(z):
    """One reciprocal completion of a unit incident column. The other columns are free."""
    if abs(np.linalg.norm(z) - 1) > 1e-10:
        raise ValueError("Nonunit column")
    size = len(z)
    s = np.eye(size, dtype=complex)
    s[0, 0] = z[0]
    b = np.linalg.norm(z[1:])
    if not b:
        return s
    s[0, 1] = s[1, 0] = b
    s[1, 1] = -z[0].conjugate()
    u = np.eye(size, dtype=complex)
    u[1:, 1] = z[1:] / b
    u[1:, 2:] = null_space(z[None, 1:].conj())
    return u @ s @ u.T


def prepare():
    from .orbital_shape import model, reduce

    data = {}
    for n in (34, 36, 12):
        cfg, direct, d = reduce.load(
            n, 40, 54.4, model.FIELDS["channel"].source(n, 54.4)
        )
        b = inv.beam(INPUT, str(n), 24)
        blocks = []
        for j in range(25):
            for spin in (0, 1):
                block = []
                for a, l, s, t, _ in d["partials"]["54.4"][str(j)]["open"]:
                    z = complex(*(s, t)[spin])
                    if a in d["visible"]:
                        k = d["visible"].index(a)
                        label = "visible"
                        expected = (
                            b.elastic[2 * j + spin]
                            if k == 0
                            else b.start[b.det.names.index((j, k, l, spin))]
                        )
                        if abs(z - expected) > 1e-11:
                            raise ValueError("Source mismatch")
                    elif d["orbitals"][a][2] > 0:
                        label = "ion"
                    elif str(a) in direct["targets"]:
                        label = "third"
                    else:
                        label = "higher"
                    block.append((a, l, label, z.real, z.imag))
                blocks.append(block)
        data[str(n)] = blocks
    save(LEDGER, dict(inputs=sha(INPUT), atoms=data))


@lru_cache(maxsize=1)
def ledger():
    d = json.loads(LEDGER.read_bytes())
    if d["inputs"] != sha(INPUT):
        raise ValueError("Wave inputs differ")
    return d["atoms"]


def channels(block, donor):
    keep = {
        "third": ("third",),
        "bound": ("third", "higher"),
        "ion": ("ion",),
        "other": ("third", "higher", "ion"),
    }[donor]
    return np.array([complex(x, y) for _, _, _, x, y in block]), np.array(
        [label in keep for _, _, label, _, _ in block]
    )


@lru_cache(maxsize=12)
def pools(atom, donor):
    return np.array(
        [
            sum(abs(z[mask]) ** 2)
            for z, mask in (channels(block, donor) for block in ledger()[atom])
        ]
    )


def verify(atom, b, x, donor):
    """Pay with actual donor amplitudes, preserving every unfunded channel."""
    debit = b.delta(x)
    new = dict(zip(b.det.names, b.start + b.change(x), strict=True))
    defect = sym = unit = 0.0
    for i, block in enumerate(ledger()[atom][: len(debit)]):
        j, spin = divmod(i, 2)
        old, mask = channels(block, donor)
        z = pay(old, mask, debit[i])
        for k, (a, l, label, _, _) in enumerate(block):
            if label == "visible" and a:
                z[k] = new[j, 1 if l == j else 2, l, spin]
        if abs(z[0] - old[0]) > 0 or any(
            z[k] != old[k]
            for k, r in enumerate(block)
            if not mask[k] and r[2] != "visible"
        ):
            raise ArithmeticError("Nonparticipating channel changed")
        defect = max(defect, abs(np.vdot(z, z) - 1))
        s = complete(z)
        sym = max(sym, np.max(abs(s.T - s)), np.max(abs(s[:, 0] - z)))
        unit = max(unit, np.max(abs(s.conj().T @ s - np.eye(len(s)))))
    pool = pools(atom, donor)[: len(debit)]
    return dict(
        column_defect=defect,
        reciprocity_defect=sym,
        unitarity_defect=unit,
        max_depletion=max(debit / pool),
        available=b.blockweight @ pool,
        net_fraction=(b.blockweight @ debit) / (b.blockweight @ pool),
        donor_distance_sq=b.blockweight
        @ ((np.sqrt(pool - debit) - np.sqrt(pool)) ** 2),
    )


def jobs(path, shard, repeats, steps):
    for last, donor, frac, mode, seed in product(
        (8, 12, 16, 24),
        ("third", "bound", "ion", "other"),
        (1.0, 0.5, 0.25, 0.125, 0.0625, 0.03125),
        ("both", "singlet", "triplet", "above2"),
        range(shard, repeats, 2),
    ):
        yield path, donor, frac, last, mode, seed, steps


def fit(job):
    path, donor, frac, last, mode, seed, steps = job
    limits = [pools(a, donor)[: 2 * (last + 1)] * frac for a in ("34", "36")]
    row = inv.fit((path, "34+36", "other", "williams", last, mode, seed, steps), limits)
    return dict(row, donor=donor, fraction=frac, channels=sha(LEDGER))


if __name__ == "__main__":
    if sys.argv[1:] == ["prepare"]:
        prepare()
    else:
        rp.launch(__doc__, jobs, fit)
