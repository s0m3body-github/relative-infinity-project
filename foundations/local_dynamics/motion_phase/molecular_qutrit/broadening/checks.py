"""Numerical resolution, acquisition and calibration checks for the route comparison."""

import argparse
from pathlib import Path
import numpy as np
from . import forecast, thermal, controls
from .study import write


def run(out):
    fits = thermal.calibration()
    mu = thermal.scan_centers()[:, 0]
    rows = []
    for name, r in (
        ("published", 1),
        ("shared", 1),
        ("free", 1),
        ("free", 0.5),
        ("free", 0),
        ("free", -0.5),
        ("free", -1),
    ):
        p = fits[name][0]
        for centers, center in (("carrier", mu * 0), ("scan", mu)):
            for mode in ("line", "window", "central", "peak", "ensemble"):
                z = forecast.predict(p[:, 0], center, r, mode, p[:, 1])
                for i, prep in enumerate(("measured", "pulses")):
                    diff = z["A"][i] - z["B"][i]
                    rows.append(
                        dict(
                            model=name,
                            r=r,
                            centers=centers,
                            mode=mode,
                            prep=prep,
                            A=z["A"][i, -1],
                            B=z["B"][i, -1],
                            gap=diff[-1],
                        )
                    )
    write(out / "sensitivity.csv", rows)
    for r in (-1, 0, 0.5, 1):
        p = fits["free"][0]
        args = (p[:, 0], mu, r, "window", p[:, 1], 1.08, "center")
        for fn in (forecast.predict, controls.simulate):

            def values(grid):
                z = fn(*args, grid)
                return np.array(list(z.values())) if isinstance(z, dict) else z

            coarse = values((241, 91))
            fine = values((481, 181))
            finer = values((601, 241))
            print(
                r,
                fn.__name__,
                "max abs refinement",
                np.max(abs(coarse - fine)),
                np.max(abs(fine - finer)),
            )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, default=Path("build/thermal-routes/results"))
    args = p.parse_args()
    args.out.mkdir(exist_ok=True, parents=True)
    run(args.out)
