"""Check the per-molecule preparation recipe against its own archived readouts."""

from statistics import mean
import numpy as np
from ..records import calibrated, folder, STATES
from .controls import ANALYZERS
from .forecast import ensemble
from .pulses import PREP, propagate
from .thermal import calibration, scan_centers


def check(width, means, r, origin, mode):
    rows = calibrated()
    out = []
    for active in (0, 1):
        ds, w = ensemble(active, width, means, r, mode, origin)
        for state in STATES:
            q = rows[folder(state, "initial")]
            for k, values in q.items():
                a, tip = ANALYZERS[k]
                if a != active:
                    continue
                u = propagate(*ds, PREP[state] + tip)
                y = w @ (abs(u[:, a, 0]) ** 2 - abs(u[:, a + 1, 0]) ** 2)
                out.append((state, k, float(mean(values)), y))
    return out


if __name__ == "__main__":
    fits = calibration()
    mu = scan_centers()[:, 0]
    for name, r in (("shared", 1), ("free", 0)):
        p = fits[name][0]
        rows = check(p[:, 0], mu, r, p[:, 1], "line")
        print(
            name,
            len(rows),
            "RMS",
            np.mean([(v - y) ** 2 for _, _, y, v in rows]) ** 0.5,
        )
        for s, k, y, v in rows:
            if s == "12":
                print(s, k, round(y, 4), round(v, 4))
