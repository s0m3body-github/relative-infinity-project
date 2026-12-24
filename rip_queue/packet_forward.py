"""Upper limit on normalized 20-degree light from other angles on a single atom."""

from simulator.job_budget import enter

if __name__ == "__main__":
    enter(exclusive=True)

import numpy as np
from fractions import Fraction
from . import (
    packet_study as st,
    packet_exact as pe,
    packet_bound as pb,
    packet_screen as scan,
)
from . import packet_threshold as pt, packet_joint as joint
from .data import save, sha
from .g_return import jsonable


def compute(labels, a, n, y, keep, target=96):
    rows = st.h.km.ROWS
    sign = 1 if target == 96 else -1
    sides = {j: "lower" if j == 96 else "upper" for j in keep}
    idx = np.isin(labels, [f"{n}/{j}:{sides[j]}" for j in keep])
    mask = np.array(labels)[idx]
    x = a[idx]
    t = scan.game(mask, x)
    if t["lower"] <= 0:
        raise ValueError("Missing feasible seed")
    t = pb.optimum(
        mask, x, np.zeros(len(mask)), y[:, target], sign, [i for i, w in t["trial"]]
    )
    t.pop("scale")  # No third-shell data in these inequalities.
    # Bound the signed ratio by adding nonnegative margins before dividing.
    q = pe.Q
    numerator = sign * pe.integer(y[:, target, 0]) * q**2
    for label, w in t["dual"]:
        j = int(label.split("/")[1].split(":")[0])
        if j not in keep or w <= 0:
            raise ValueError("Invalid certificate")
        side = sides[j]
        numerator += pe.integer(w) * pe.pair(y[:, j], rows[j][side], side)
    denominator = pe.integer(y[:, target, 1]) * q**2
    top = 0
    for i, (v, d) in enumerate(zip(numerator, denominator, strict=True)):
        if d <= 0:
            raise ValueError("Nonpositive integrated yield")
        if v * denominator[top] > numerator[top] * d:
            top = i
    upper = Fraction(numerator[top], denominator[top])
    t.update(
        exact=str(sign * upper),
        bound=sign * np.nextafter(float(upper), np.inf),
        closest=top,
    )
    ids = [*keep, target]
    pred = sum(w * y[i, ids] for i, w in t["trial"])
    t.update(rows=[(j, rows[j]) for j in ids], prediction=pred[:, 0] / pred[:, 1])
    if (
        min(sum(w * x[:, i] for i, w in t["trial"])) < -1e-8
        or abs(t["bound"] - t["prediction"][-1]) > 1e-8
    ):
        raise ArithmeticError("Numerical trial disagrees with bound")
    return t


def study(root):
    data = pt.library(root)
    labels, a, b = scan.build(data)
    old, _ = joint.original()
    a = a[:, len(old) :]
    out = dict(
        code=sha(__file__),
        sources=[sha(f / "nominal/manifest.json") for f in (root, root / "coupled")],
        tests={},
    )
    for n in ("34", "36"):
        y = data[n][0][len(old) :]
        for tag, keep, target in [
            ("four", [46, 98, 102], 96),
            ("five", [46, 98, 99, 102], 96),
            ("shape", [98, 99, 102], 96),
            ("population", [96, 98, 99, 102], 46),
        ]:
            r = compute(labels, a, n, y, keep, target)
            print(n, tag, r["bound"], r["prediction"], r["dual"], flush=True)
            out["tests"][n + "-" + tag] = r
    save(root / "forward.json", jsonable(out))


if __name__ == "__main__":
    study(st.ROOT)
