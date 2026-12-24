"""Profile the control-only correlation on the carrier-bin branch of the scan."""

from functools import lru_cache
import argparse
import json
from pathlib import Path
import numpy as np
from scipy.optimize import minimize_scalar
from . import forecast, thermal, controls
from .study import TIMINGS, PREPARATIONS, write


def control_selection(rows):
    selected = {}
    for prep in PREPARATIONS:
        candidates = (
            v
            for v in rows
            if v["centers"] == "scan" and v["prep"] == prep and v["reserve"] == "all"
        )
        best = min(candidates, key=lambda v: float(v["train_rms"]))
        selected[prep] = {
            "clock": best["clock"],
            "spacing_us": float(best["spacing"]),
            "correlation": float(best["r"]),
            "control_rms": float(best["train_rms"]),
        }
    return selected


def profile_minimum(grid, loss, objective):
    """Refine the sampled minima and both boundary intervals of the correlation scan."""
    candidates = [(objective(r), r) for r in (-1, 1)]
    brackets = [(grid[0], grid[1]), (grid[-2], grid[-1])]
    for k in range(1, len(grid) - 1):
        if loss[k] <= min(loss[k - 1], loss[k + 1]):
            brackets.append((grid[k - 1], grid[k + 1]))
    for bounds in brackets:
        opt = minimize_scalar(objective, bounds=bounds, method="bounded")
        candidates.append((opt.fun, opt.x))
    return min(candidates)


def run(out):
    p = thermal.calibration()["free"][0]
    target = controls.observed()
    rows = []
    for source, center in (
        ("scan", thermal.scan_centers()[:, 0]),
        ("carrier", np.zeros(2)),
        ("peak", np.array([0.0, 0.1])),
    ):
        for clock, spacing in TIMINGS:

            @lru_cache(maxsize=512)
            def mse(r):
                sim = controls.simulate(
                    p[:, 0], center, r, "line", p[:, 1], spacing, clock, (481, 181)
                )
                return np.mean((sim - target) ** 2, axis=2)

            grid = np.linspace(-1, 1, 25)
            scan = np.array([mse(v) for v in grid])
            for i, prep in enumerate(PREPARATIONS):
                for reserve in ("all", 0, 1, 2):
                    train = [j for j in range(3) if j != reserve]
                    loss = scan[:, i, :][:, train].mean(axis=1)

                    def objective(r):
                        return mse(r)[i, train].mean()

                    _, r = profile_minimum(grid, loss, objective)
                    z = forecast.predict(
                        p[:, 0], center, r, "line", p[:, 1], spacing, clock
                    )
                    a, b = z["A"][i], z["B"][i]
                    obs = forecast.observations()
                    rows.append(
                        dict(
                            centers=source,
                            clock=clock,
                            spacing=spacing,
                            prep=prep,
                            reserve=reserve,
                            r=r,
                            train_rms=objective(r) ** 0.5,
                            test_rms=(
                                np.mean(mse(r)[i]) ** 0.5
                                if reserve == "all"
                                else mse(r)[i, reserve] ** 0.5
                            ),
                            gap=a[-1] - b[-1],
                            A=a[-1],
                            B=b[-1],
                            gap_rms=np.mean(((a - b) - (obs["A"] - obs["B"])) ** 2)
                            ** 0.5,
                        )
                    )
    write(out / "correlation_profile.csv", rows)
    (out / "control_selection.json").write_text(
        json.dumps(control_selection(rows), indent=2) + "\n"
    )
    for center in ("scan", "carrier", "peak"):
        for p in PREPARATIONS:
            group = [
                v
                for v in rows
                if v["centers"] == center and v["prep"] == p and v["reserve"] == "all"
            ]
            print(min(group, key=lambda v: v["train_rms"]))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--out", type=Path, default=Path("build/thermal-routes/results")
    )
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    run(args.out)
