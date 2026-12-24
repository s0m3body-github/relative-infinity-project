"""Independent unrefocused controls, including Table 1 storage rotations."""

from statistics import mean
import numpy as np
from ..records import calibrated, folder
from .forecast import inputs, ensemble
from .pulses import PLAIN, PREP, propagate

ANALYZERS = {
    "0011": (0, []),
    "1122": (1, []),
    "0110_Re": (0, [(0, 0.5, -0.5)]),
    "0110_Im": (0, [(0, 0.5, 1)]),
    "1221_Re": (1, [(1, 0.5, -0.5)]),
    "1221_Im": (1, [(1, 0.5, 1)]),
    "0220_Re": (0, [(1, 1, -0.5), (0, 1, -0.5), (0, 0.5, 0.5)]),
    "0220_Im": (0, [(1, 1, -0.5), (0, 1, 1), (0, 0.5, 0)]),
}


def observed():
    rows = calibrated()
    return np.array(
        [
            [float(mean(rows[folder(s, "plain")][k])) for k in ANALYZERS]
            for s in ("0", "1", "2")
        ]
    )


def simulate(width, center, r, mode, origin, spacing, clock, grid):
    measured = np.diagonal(inputs()[:3], axis1=1, axis2=2).real
    out = np.zeros((2, 3, len(ANALYZERS)))
    for active in (0, 1):
        ds, w = ensemble(active, width, center, r, mode, origin, grid)
        base = propagate(*ds, PLAIN, spacing, clock)
        prepared = np.stack(
            [propagate(*ds, PREP[s], spacing, clock)[:, :, 0] for s in ("0", "1", "2")],
            axis=-1,
        )
        for k, (a, pulses) in enumerate(ANALYZERS.values()):
            if a != active:
                continue
            u = (propagate(*ds, pulses, spacing, clock) @ base) if pulses else base

            def values(v):
                return w @ (abs(v[:, a, :]) ** 2 - abs(v[:, a + 1, :]) ** 2)

            out[0, :, k] = measured @ values(u)
            out[1, :, k] = values(u @ prepared)
    return out
