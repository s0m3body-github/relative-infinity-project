"""Allow independent spin phases and bound every point of the two-strength square."""

import argparse
import numpy as np
from ... import generate, readout
from . import material as m, phase


def experiment(e, angles, centres, cell_radius, training):
    det, *_ = m.prepare(34, e, angles, 1, m.PRIMARY, training["scale"])
    spins = []
    for i, d in enumerate(det.spin):
        z = d.base[:, :, i] + d.change(centres)
        dz = d.slope * cell_radius + d.remainder
        spins.append((z, dz, (0.25, 0.75)[i]))
    return det, spins


def backward(centres, delta, f, *, sample=experiment):
    det, ss = sample(
        54.4, [100], np.r_[centres, f["primary"]["strength"]], delta, f
    )
    ranges = []
    middle = 0.0
    for z, dz, w in ss:
        scale = w * det.weights
        lo = (np.maximum(0, abs(z[:-1, 0]) - dz[0]) ** 2) @ scale
        hi = ((abs(z[:-1, 0]) + dz[0]) ** 2) @ scale
        ranges.append([float(lo.min()), float(hi.max())])
        middle += (abs(z[-1, 0]) ** 2) @ scale
    return dict(
        range=np.sum(ranges, axis=0).tolist(),
        spins=ranges,
        diagonal_check=float(middle),
    )


def magnetic(centres, cell_radius, f, *, sample=experiment):
    rows = list(phase.observations())
    angles = sorted({r["angle"] for r in rows})
    _, ss = sample(16.5, angles, centres, cell_radius, f)
    spins = []
    for z, dz, w in ss:
        a, b = z[:, :, 1], z[:, :, 2]
        da, db = dz[:, 1], dz[:, 2]
        pa, pb = w * abs(a) ** 2, w * abs(b) ** 2
        ea, eb = w * (2 * abs(a) + da) * da, w * (2 * abs(b) + db) * db
        c = w * b * np.conjugate(a)
        dc = w * (abs(a) * db + abs(b) * da + da * db)
        spins.append(
            dict(
                trace=pa + 2 * pb,
                trace_error=ea + 2 * eb,
                lam=(pa, ea),
                real=(c.real, dc),
                imag=(c.imag, dc),
            )
        )
    if sum(np.min(s["trace"] - s["trace_error"]) for s in spins) <= 0:
        raise ValueError("A positive trace is required")

    def constrain(active, width):
        size = len(centres)
        outer = np.ones((size, size), dtype=bool)
        inner = outer.copy()
        for row in active:
            i = angles.index(row["angle"])
            k = row["parameter"]
            bands = (
                row["outer_bar"]
                if width == "pixels"
                else [
                    row["observed"] - width * (row["observed"] - row["lower"]),
                    row["observed"] + width * (row["upper"] - row["observed"]),
                ]
            )
            for endpoint, sign in zip(bands, (1, -1), strict=True):
                values = []
                errors = []
                for s in spins:
                    n, dn = s[k]
                    values.append(sign * (n[:, i] - endpoint * s["trace"][:, i]))
                    errors.append(
                        dn[:, i] + abs(endpoint) * s["trace_error"][:, i] + 2e-13
                    )
                outer &= (values[0] + errors[0])[:, None] + (values[1] + errors[1])[
                    None, :
                ] >= 0
                inner &= (values[0] - errors[0])[:, None] + (values[1] - errors[1])[
                    None, :
                ] >= 0
        where = np.argwhere(inner)
        witness = None if len(where) == 0 else centres[where[len(where) // 2]].tolist()
        return dict(
            outer_cells=int(outer.sum()),
            certified_cells=int(inner.sum()),
            witness=witness,
        )

    pairs = [r for r in rows if r["angle"] in (20, 60) and r["parameter"] == "lam"]
    positive = [r for r in rows if r["lower"] <= r["wang"] <= r["upper"]]
    return dict(
        two_populations=constrain(pairs, 1),
        two_populations_outer_picks=constrain(pairs, "pixels"),
        all_reference=constrain(positive, 1),
        all_reference_outer_picks=constrain(positive, "pixels"),
        all_one=constrain(rows, 1),
        all_two=constrain(rows, 2),
    )


def run(cells):
    f = readout.archive(m.DATA / "fit-d1-r8-a6.json")
    centres = np.linspace(-1 + 1 / cells, 1 - 1 / cells, cells)
    return dict(
        cells_per_spin=cells,
        backward=backward(centres, 1 / cells, f),
        phase=magnetic(centres, 1 / cells, f),
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--cells", type=int, default=1024)
    a = p.parse_args()
    generate.save_json(m.DATA / "spin-room.json", run(a.cells))
