"""Verify frozen packet exclusions with integer arithmetic, without solving an LP."""

from simulator.job_budget import enter

if __name__ == "__main__":
    enter(exclusive=True)

import json
from fractions import Fraction
import numpy as np
from . import packet_study as st, packet_threshold as pt, packet_screen as scan
from . import packet_joint as joint, packet_figures as pf, flight_scores as fs
from .data import save, sha
from .g_return import jsonable

BITS = 256
Q = 1 << BITS


def integer(x):
    v = np.ldexp(x, BITS)
    if not np.all(np.isfinite(v)) or not np.all(v == np.trunc(v)):
        raise ArithmeticError("Input does not fit exact common denominator")
    if np.ndim(v) == 0:
        return int(v)
    return np.frompyfunc(int, 1, 1)(v)


def pair(y, endpoint, side):
    if side not in ("lower", "upper") or min(y[:, 1]) <= 0:
        raise ValueError("Invalid ratio")
    residual = integer(y[:, 0]) * Q - integer(y[:, 1]) * integer(endpoint)
    return residual if side == "lower" else -residual


def group(values, g):
    if np.min(g) < 0 or np.max(abs(g.sum(axis=0) - 1)) > 1e-14:
        raise ValueError("Invalid packet groups")
    # The quadrature coefficients sum to one up to binary rounding.
    # Divide by their exact sum, rounding each upper bound toward +infinity.
    weights = integer(g).T
    terms = weights @ values[: len(g)]
    upper = -((-terms * Q) // weights.sum(axis=1))
    return np.r_[upper, values[len(g) :] * Q]


def verify(data, dual, outer=None, groups=None, omit=0):
    """Integer weights have one factor Q, and every ratio margin has two."""
    values = np.zeros(len(data["34"][0]), dtype=object)
    coeff = 0
    for key, w in dual:
        point, side = key.split(":")
        source, *path = point.split("/")
        i = int(path[-1])
        y, third = data[source]
        if w <= 0 or side not in ("lower", "upper"):
            raise ValueError("Invalid inequality")
        if len(path) == 2:
            if path[0] != "n3" or source not in ("34", "36"):
                raise ValueError("Unknown third shell")
            row = st.h.td.readings()[i]
            sign = 1 if side == "upper" else -1
            coeff += (
                integer(w) * sign * (2 * integer(row[side]) - integer(row["observed"]))
            )
            margin = -sign * Q * integer(third[:, i])
        else:
            e = source.split("-")[-1]
            if source == "spin":
                row = fs.spin_labels()[i][-1]
            elif source in pf.controls.KEYS:
                row = (outer[e] if outer and e in outer else st.p.ds.rows()[e])[i]
            else:
                row = st.h.km.ROWS[i]
            if i == 105 or not (row["priority"] or e == "100" and i < 25):
                raise ValueError("Disputed integral or unenrolled point")
            margin = pair(y[:, i], row[side], side)
        values += integer(w) * margin
    if groups is not None:
        values = group(values, groups)
    values = values[omit:]
    high = Fraction(max(values), Q ** (4 if groups is not None else 3))
    c = Fraction(coeff, Q**2)
    if high >= 0:
        raise ArithmeticError("A column is not excluded")
    out = dict(
        columns=len(values),
        worst=int(np.argmax(values)),
        maximum=str(high),
        coefficient=str(c),
        dual=dual,
    )
    if c > 0:
        out["minimum_exact"] = str(-high / c)
        out["minimum_lower"] = np.nextafter(float(-high / c), -np.inf)
    return out


def study(root):
    data = pt.library(root)

    def read(name):
        return json.loads((root / (name + ".json")).read_bytes())

    reports = [
        "limits",
        "threshold",
        "bound",
        "beam",
        "figures",
        "replay",
        "spin",
        "joint",
        "certificate",
        "isolate",
    ]
    out = dict(
        code=sha(__file__),
        sources={name: sha(root / (name + ".json")) for name in reports},
        certificates={},
        surveys={},
    )
    for name in pf.controls.KEYS:
        f = root / "controls" / (name + ".npy")
        if sha(f) != read("controls/manifest")["files"][name]:
            raise ValueError("Changed control")
        data[name] = np.load(f, mmap_mode="r"), None
    for name, digest in read("beam")["files"].items():
        f = root / ("fold-" + name + ".npy")
        if sha(f) != digest:
            raise ValueError("Changed beam")
        data[name] = np.load(f, mmap_mode="r"), None
    if sha(root / "spin.npz") != read("spin")["output"]:
        raise ValueError("Changed spin")
    data["spin"] = np.load(root / "spin.npz")["counts"], None
    old, g = joint.original()
    outer = pf.envelopes()
    limits = read("limits")["tests"]
    t = read("figures")["tests"]
    for name, v, kw in [
        ("packets", limits["packets"], dict(omit=len(old))),
        ("grouped", limits["grouped"], dict(groups=g)),
        ("independent", read("threshold")["tests"]["drop-integral"], {}),
        ("all-energies", limits["drop-integral"]["minimum"], {}),
        ("outer-pair", t["pair"]["minimum"], dict(outer=outer)),
        ("outer-with-spin", t["all"]["minimum"], dict(outer=outer)),
        ("wide", read("beam")["tests"]["0.025"]["with_third"], {}),
    ]:
        proof = verify(data, v["dual"], **kw)
        if "estimate" in v:
            if abs(v["estimate"] - proof["minimum_lower"]) > 1e-8:
                raise ArithmeticError("Wrong boundary")
        elif "minimum_lower" in proof:
            raise ArithmeticError("Not excluded for all scales")
        print(
            name,
            len(v["dual"]),
            proof["columns"],
            float(Fraction(proof["maximum"])),
            proof.get("minimum_lower"),
            flush=True,
        )
        out["certificates"][name] = proof
    for name, coupled in [("packet", False), ("supply", True)]:
        path = root / "coupled" if coupled else root
        specs, hashes = st.calibrated(path, coupled)
        info = json.loads((path / "nominal/manifest.json").read_bytes())
        if info["calibration"] != hashes:
            raise ValueError("Changed training")
        with np.load(path / "nominal/34.npz") as z:
            np.testing.assert_array_equal(specs[info["indices"]], z["spec"])
        stats = dict(
            input=sha(path / "nominal/manifest.json"),
            total=len(specs),
            entries=len(info["indices"]),
            forward={},
            defect=0.0,
            reciprocity=0.0,
        )
        good = np.ones(stats["entries"], bool)
        for target in scan.NAMES:
            with np.load(path / "nominal" / (target + ".npz")) as z:
                c = z["counts"]
                passed = (
                    abs(st.p.ds.et.signed(st.h.km.ROWS, c[:, :, 0] / c[:, :, 1])) <= 1
                )
                hits = passed[:, 0] & passed[:, 13]
                stats["forward"][target] = hits.sum()
                good &= hits
                stats["defect"] = max(stats["defect"], z["defect"].item())
                stats["reciprocity"] = max(
                    stats["reciprocity"], z["reciprocity"].item()
                )
        stats["forward_joint"] = np.flatnonzero(good)
        out["surveys"][name] = stats
        print(name, stats["entries"], len(stats["forward_joint"]), flush=True)
    save(root / "exact.json", jsonable(out))


if __name__ == "__main__":
    study(st.ROOT)
