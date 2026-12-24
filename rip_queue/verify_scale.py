"""Recheck the separating combination on raw count pairs using rational arithmetic."""

from fractions import Fraction as F
import json
from pathlib import Path
import sys
import numpy as np
from . import interval_audit as h
from .data import save, sha


def verify(root):
    t = json.loads((root / "threshold.json").read_bytes())
    proof = t["all"]["dual"]
    rows = h.td.readings()
    co = {}
    witness = []
    for label, w in proof["witness"]:
        name, side = label.split(":")
        source, *key = name.split("/")
        if source not in co:
            path = root / (source + ".npz")
            if sha(path) != t["inputs"][source]:
                raise ValueError("Changed detector counts")
            with np.load(path) as arrays:
                co[source] = dict(arrays)
        data = co[source]
        i = int(key[-1])
        if key[0] == "n3":
            row = rows[i]
            limit = 2 * F(row[side]) - F(row["observed"])
            margins = [F(float(x)) for x in data["third"][:, i]] + [-limit]
        else:
            row = h.km.ROWS[i]
            if not row["priority"] or i == 105:
                raise ValueError("Unexpected absolute scale or non-priority constraint")
            limit = F(row[side])
            pairs = data["counts"][:, i]
            if min(pairs[:, 1]) <= 0:
                raise ValueError("Invalid denominator")
            margins = [F(float(n)) - limit * F(float(d)) for n, d in pairs] + [F(0)]
        if side == "upper":
            margins = [-v for v in margins]
        elif side != "lower":
            raise ValueError("Unknown bound")
        weight = F(w) / max(map(abs, margins))
        if weight <= 0:
            raise ValueError("Nonpositive dual coefficient")
        witness.append([label, weight, margins])
    values = [sum(w * v[j] for _, w, v in witness) for j in range(len(witness[0][2]))]
    if max(values) >= 0:
        raise ArithmeticError("No strict separation")
    return dict(
        components=len(values) - 1,
        maximum_event=float(max(values[:-1])),
        scale_coefficient=float(values[-1]),
        constraints=len(witness),
        dual=[[label, str(weight)] for label, weight, _ in witness],
        column_sums=list(map(float, values)),
    )


if __name__ == "__main__":
    root = Path(sys.argv[1])
    result = verify(root)
    print({k: v for k, v in result.items() if k not in ("dual", "column_sums")})
    save(root / "verified.json", result)
