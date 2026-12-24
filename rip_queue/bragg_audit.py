"""Recompute the weakest rectangle with finer direct integration."""

import sys
import json
from pathlib import Path
import numpy as np
from simulator.job_budget import enter
from . import continuous_bragg as c
from .data import save, sha
from .g_return import jsonable


def check(file):
    t = json.loads(file.read_bytes())
    if t["code"] != sha(c.__file__):
        raise ValueError("Continuous calculation changed")
    co = np.load(file.with_suffix(".npz"))["coefficients"]
    i, j = t["worst"]
    a = t["weight_upper"][i][j]
    result = []
    for k, l in [(i, j), (i + 1, j), (i, j + 1), (i + 1, j + 1)]:
        dt, base = t["kicks_s"][k], t["baselines_m"][l]
        arms, w, _ = c.bp.flight(dt, 1024)
        values, errors = [], []
        for n, ch in [(1, "upper"), (0, "wide")]:
            za, zb = arms[n] + c.H
            y, e = c.ph.placement_prefixes(1024, 4, c.H, ch, samples=(w, za, zb, base))
            values.append(y[:, -1])
            errors.append(
                sum(v for key, v in e.items() if key != "interpolation_bound_rad")
            )
        diff = abs(np.array(values) - co[k, l]).max()
        if diff > 2e-8:
            raise ArithmeticError("Unexplained quadrature difference")
        stat = np.asarray(t["stat"])
        v = np.array([a, a - 1]) / stat
        z = v @ values
        z[0] -= v @ t["observed"]
        timing = sum(
            t["errors_per_unit_scale"][key] for key in ("kick_rad", "baseline_rad")
        )
        lower = (
            z[0] - c.ph.ball_span(z) - abs(v) @ (np.array(errors) + c.SCALE * timing)
        )
        result.append(
            dict(
                kick_s=dt,
                baseline_m=base,
                coefficients_rad=values,
                max_change_rad=diff,
                lower=lower,
            )
        )
    return dict(corners=result, lower=min(r["lower"] for r in result), weight_upper=a)


if __name__ == "__main__":
    enter()
    path = Path(sys.argv[1])
    r = check(path)
    print(r["lower"], max(v["max_change_rad"] for v in r["corners"]))
    save(path.with_suffix(".direct.json"), jsonable(r))
