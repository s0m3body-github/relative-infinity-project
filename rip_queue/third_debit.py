"""Reconstruct the 2006 detector after the inverse 54.4 eV column has been paid for."""

import json
import numpy as np
from quantum.electron_current.collision_light.response.material_channels import (
    measurements,
    integrals,
    n3,
    model,
)
from quantum.electron_current.collision_light.response import mixture
from quantum.electron_current.collision_light import records
from . import excitation_donors as donors
from . import excitation_inverse as inv
from .data import save, sha
from .relative_motion import ROOT

FILE = ROOT / "third-waves.json"


def prepare():
    from .orbital_shape import model as fields, reduce

    inputs = {}
    for n in (34, 36):
        _, direct, data = reduce.load(
            n, 40, 54.4, fields.FIELDS["channel"].source(n, 54.4)
        )
        blocks, defect = reduce.outgoing(data, direct, "raw", 0)
        if defect > 2e-6:
            raise ArithmeticError("Raw column defect")
        inputs[str(n)] = dict(
            direct=direct,
            blocks={
                j: [
                    [a, l, [[z.real, z.imag] for z in spin], first]
                    for a, l, spin, first in row
                ]
                for j, row in blocks.items()
            },
        )
    save(FILE, inputs)


def readings():
    return measurements.observations() + [
        dict(
            orbital=r["orbital"],
            **{k: float(r[k]) for k in ("observed", "lower", "upper", "pecs", "ccc")}
        )
        for r in records.rows(model.DATA / "williams2006_totals.csv")
    ]


def measure(direct, blocks, proj, rows):
    angular = {
        a: n3.angular_readout(direct, blocks, a)
        for a in {r["angle_deg"] for r in rows if "angle_deg" in r}
    }
    totals = [n3.projected_totals(direct, p, blocks) for p in proj]
    values = [
        (angular[r["angle_deg"]] if "angle_deg" in r else totals[-1])[r["orbital"]]
        for r in rows
    ]
    error = [mixture.signed_error(y, r) for r, y in zip(rows, values, strict=True)]
    return dict(
        prediction=values,
        signed_bars=error,
        passes=sum(abs(x) <= 2 for x in error),
        common_scale=measurements.shared_scale(values, rows, 2),
        spread=max(abs(totals[-1][k] - totals[0][k]) for k in totals[-1]),
        totals=totals[-1],
    )


def debit(atom, blocks, f):
    """Update 2s and 2p as well, so their two detector readings can be cross-checked."""
    b = inv.beam(donors.INPUT, atom, f["last"])
    x = np.array(f["x"])
    net = b.delta(x)
    new = dict(zip(b.det.names, b.start + b.change(x), strict=True))
    for i, block in enumerate(donors.ledger()[atom][: len(net)]):
        j, spin = divmod(i, 2)
        old, mask = donors.channels(block, f["donor"])
        z = donors.pay(old, mask, net[i])
        for a, l, amp, _ in blocks[j]:
            (k,) = [k for k, r in enumerate(block) if (a, l) == tuple(r[:2])]
            if abs(amp[spin] - old[k]) > 1e-12:
                raise ArithmeticError("Third-shell input disagrees with ledger")
            if block[k][2] == "visible":
                amp[spin] = new[j, 1 if l == j else 2, l, spin]
            else:
                amp[spin] = z[k]


def replay(panels):
    inputs = json.loads(FILE.read_bytes())
    rows = readings()
    result = dict(
        sha=sha(FILE),
        rows=rows,
        references={
            k: [mixture.signed_error(r[k], r) for r in rows] for k in ("pecs", "ccc")
        },
    )
    for atom, d in inputs.items():
        direct = d["direct"]
        proj = [integrals.generate_projector(direct, n) for n in (144, 320)]
        table = result[atom] = {}
        for name, panel in [("bare", None), *panels.items()]:
            if panel and "trial" not in panel:
                continue
            blocks = {
                int(j): [
                    (a, l, [complex(*v) for v in pair], first)
                    for a, l, pair, first in row
                ]
                for j, row in d["blocks"].items()
            }
            if panel:
                debit(atom, blocks, panel["trial"])
            row = table[name] = measure(direct, blocks, proj, rows)
            if (
                panel
                and abs(
                    row["totals"]["2p"] - panel["scores"][atom]["integrals"]["two_p"]
                )
                > 1e-9
            ):
                raise ArithmeticError("Replayed 2p integral changed")
    return result


if __name__ == "__main__":
    prepare()
