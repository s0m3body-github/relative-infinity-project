"""Enclose common and spin-dependent exchange strengths on the measured detectors."""

if __name__ == "__main__":
    from simulator.job_budget import enter

    enter(exclusive=True)


import numpy as np
from ... import generate, readout
from ..angular_exchange import primary
from ..pair_contact import diagnostics
from ..separated_pair import bounds, material, phase, phase_bounds, spin_room
from . import model


def calculate(cells=8192, spin_cells=1024):
    field = model.FIELDS["channel"]
    fit = model.load_fit(field)

    def problem(n, e, work, angles, scale):
        return (*field.prepare(n, e, angles), material.outgoing)

    result = diagnostics.scan(34, None, fit, cells, problem=problem)
    rows = [r for r in primary.points("orbitals") if r.channel == "two_p"]
    det, ss, direct, *_ = field.prepare(34, 54.4, [r.angle for r in rows])
    saved = readout.archive(model.DATA / "n34-54.4-channel.json")["laws"]["distorted"][
        "totals"
    ]["224"]["2p"]
    bounds.optical_bounds(det, ss, direct, fit, rows, saved, cells, result)
    rows = list(phase.observations())
    det, *_ = field.prepare(34, 16.5, sorted({r["angle"] for r in rows}))
    low = readout.archive(model.DATA / "n34-16.5-channel.json")["laws"]["distorted"][
        "low"
    ]
    result["phase"] = phase_bounds.enclose(det, rows, fit, low, cells)

    def sample(e, angles, centres, radius, training):
        detector, *_ = field.prepare(34, e, angles)
        spins = [
            (
                d.base[:, :, i] + d.change(centres),
                d.slope * radius + d.remainder,
                (0.25, 0.75)[i],
            )
            for i, d in enumerate(detector.spin)
        ]
        return detector, spins

    centres = np.linspace(-1 + 1 / spin_cells, 1 - 1 / spin_cells, spin_cells)
    result["independent_spins"] = dict(
        cells=spin_cells,
        backward=spin_room.backward(centres, 1 / spin_cells, fit, sample=sample),
        phase=spin_room.magnetic(centres, 1 / spin_cells, fit, sample=sample),
    )
    return dict(result, common_cells=cells)


if __name__ == "__main__":
    generate.save_json(model.DATA / "bounds.json", calculate())
