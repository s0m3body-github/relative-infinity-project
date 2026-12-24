"""One prospective monochromatic spin contrast for the selected 54.4 eV columns."""

import json
import numpy as np
from quantum.electron_current.collision_light.response.distorted_return.spin import (
    asymmetry,
)
from . import excitation_donors as donors, excitation_inverse as inv
from .relative_motion import ROOT
from .data import save, sha
from .g_return import jsonable

FILE = ROOT / "ionization.json"


def prepare():
    from .orbital_shape import model, reduce

    atoms = {}
    for n in (34, 36):
        folder = model.FIELDS["channel"].source(n, 54.4)
        cfg, _, data = reduce.load(n, 40, 54.4, folder)
        direct = json.loads(
            json.dumps(
                reduce.born.calculate(
                    n, folder / f"n{n}-r40", 54.4, config=cfg, ionization=True
                )
            )
        )
        projections = [
            reduce.integrals.generate_projector(direct, order) for order in (144, 224)
        ]
        base = np.array([sum(p["born_totals"].values()) for p in projections])
        norm = np.zeros((113, 2))
        shift = np.zeros((2, 113, 2))
        unweighted = np.zeros(50)
        for j in range(113):
            raw = {
                (a, l): np.array([complex(*s), complex(*t)])
                for a, l, s, t, _ in data["partials"]["54.4"][str(j)]["open"]
            }
            wj = np.pi * (2 * j + 1) / direct["ki"] ** 2
            for i, (a, l, first) in enumerate(direct["born"][str(j)]):
                z = raw[a, l]
                norm[j] += wj * abs(z) ** 2
                if j <= 24:
                    unweighted[2 * j : 2 * j + 2] += abs(z) ** 2
                for m, proj in enumerate(projections):
                    b, k, r, h = proj["projected"][str(j)][i]
                    if (a, l) != (b, k):
                        raise ArithmeticError("Different ionic exit")
                    v = complex(r, h)
                    off = v - 1j * first
                    shift[m, j] += 2 * wj * (z * off.conjugate()).real
                    base[m] += wj * (abs(off) ** 2 - abs(v) ** 2)
        np.testing.assert_allclose(
            unweighted, donors.pools(str(n), "ion"), rtol=0, atol=1e-12
        )
        atoms[str(n)] = dict(
            base=base,
            norm=norm,
            shift=shift,
            positive_states=len(direct["targets"]),
            energy=54.4,
            last=112,
        )
    save(FILE, jsonable(dict(channels=sha(donors.LEDGER), atoms=atoms)))


def record(row, f, atom):
    mult = np.ones((113, 2))
    if f:
        b = inv.beam(donors.INPUT, atom, f["last"])
        debit = b.delta(np.array(f["x"]))
        pool = donors.pools(atom, "other")[: len(debit)]
        mult[: f["last"] + 1] = np.sqrt(1 - debit / pool).reshape(-1, 2)
    finite = (mult**2 * np.array(row["norm"])).sum(axis=0)
    full = (
        finite
        + np.array(row["base"])[:, None]
        + (mult * np.array(row["shift"])).sum(axis=1)
    )

    def triplet(v):
        return [*v, asymmetry(*v)]

    return dict(
        mode=f["mode"] if f else "bare",
        finite=triplet(finite),
        completed=triplet(full[1]),
        spread=abs(asymmetry(*full[1]) - asymmetry(*full[0])),
    )


def forecast(fits):
    d = json.loads(FILE.read_bytes())
    if d["channels"] != sha(donors.LEDGER):
        raise ValueError("Different ionization source")
    out = dict(sha=sha(FILE))
    for atom, row in d["atoms"].items():
        out[atom] = dict(
            energy=row["energy"],
            positive_states=row["positive_states"],
            last=row["last"],
            bare=record(row, None, atom),
            forecasts=[record(row, f, atom) for f in fits],
        )
    return out


if __name__ == "__main__":
    prepare()
