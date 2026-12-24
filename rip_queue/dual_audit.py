"""Verify node records, solve the two internal amplitudes and replay archived detectors."""

from simulator.job_budget import enter

if __name__ == "__main__":
    enter(exclusive=True)

import argparse
import hashlib
import json
from pathlib import Path

import numpy as np

from . import dual_bounds as db
from . import echo_audit as ea
from .data import save, sha
from .g_return import jsonable

dt = db.dt
ds = dt.ds
sw = ds.sw
ar = sw.ar
pool = ea.pool


def direct(z, r, x):
    """Solve (I-RZ)l=Tx for the outward internal wave l."""
    t = np.sqrt(1 - r * r)
    a = np.eye(2) - r[..., None] * z
    inside = np.linalg.solve(a, (t * x)[..., None])
    return r * x - t * (z @ inside)[..., 0]


def spin_comparison(e, packets, change, raw, rows):
    """Keep the original ionization table and the regenerated sector side by side."""
    weight = np.pi * (2 * np.arange(113) + 1) * ds.es.HARTREE / (2 * e)
    old = np.array(raw["ion"])
    new = old.copy()
    increment = old.copy()
    for j, w in packets.items():
        active = w["orbitals"][w["labels"][:, 0], 2] > 0
        new[j] = (abs(w["start"][:, active]) ** 2).sum(axis=1)
        increment[j] += (abs((w["start"] + change[j][0])[:, active]) ** 2).sum(
            axis=1
        ) - new[j]
    packet = ar.fletcher(e, packets, change, {"ion": new}, rows)
    pair = weight @ increment
    score = ar.f.score(ar.f.spin.asymmetry(*pair), rows[f"{e:g}"])
    return {
        "packet": packet,
        "increment": {"pair": pair, **score},
        "baseline_change": abs(new - old).max(),
        "difference": abs(packet["asymmetry"] - score["asymmetry"]),
    }


def replay(m, extra, key, i, law, rate, offset=0.0, narrow=False):
    n, e, packets, det = m.beams[key]
    energy = round(e + offset, 3)
    wide = extra is not None and not narrow
    if offset and e != 54.4:
        raise ValueError("Unexpected offset")
    if wide or offset:
        packets = pool.pb.packets(
            extra if offset else sw.LOCAL,
            extra,
            n,
            energy,
            pool.WIDE if wide else ar.laws.SECTORS,
        )
    pair = ds.dl.PAIRS[i]
    modes, g, x = ds.basis(packets, pair)
    z = ds.flight(pair, energy)[1][law]
    r = 1 / (1 + rate * g * ds.MASK[law, :, None])
    delta = direct(z, r, x) - x
    change = {
        j: (v @ delta[h, :, :, None])[..., 0][None]
        for h, (j, v) in enumerate(modes.items())
    }
    defect = max(
        np.max(abs((abs(w["start"] + change[j]) ** 2).sum(axis=-1) - 1))
        for j, w in packets.items()
    )
    if not defect < 1e-8:
        raise ArithmeticError("Unbalanced direct prediction")
    if det is None:
        if key == "36-147" and wide:
            comparison = spin_comparison(
                e, packets, change, m.ions[key], m.data["fletcher"]
            )
            np.testing.assert_allclose(
                comparison["baseline_change"], 6.624260945e-8, atol=1e-12, rtol=0.0
            )
            return {
                "flux_defect": defect,
                "sensitivity": comparison,
                **comparison["increment"],
            }
        return dict(
            flux_defect=defect,
            **ar.fletcher(e, packets, change, m.ions[key], m.data["fletcher"]),
        )
    run = (
        pool.ab.orbital_shape.raw_target(n, energy, sw.LOCAL.parent / "beam")
        if offset
        else det.run
    )
    d = pool.Readout(n, energy, run, packets, det.det)
    counts = d.counts(change)
    rows = m.rows[f"{e:g}"]
    b = ea.read(rows, counts)
    b.update(flux_defect=defect, integral_change=d.spread)
    if e == 100:
        b.update(
            training_passes=sum(abs(b["signed"][:25]) <= 1),
            training_rms=np.mean((2 * b["signed"][:25]) ** 2) ** 0.5,
        )
    if e == 54.4:
        b["deposit"] = (1 - r * r) * abs(x) ** 2
        b["eigenphase"] = np.sort(np.angle(np.linalg.eigvals(z)))
        if not offset and n != 12:
            b["third"] = ar.third_shell(n, packets, change)
            p = ds.Profile(
                ds.et.search.Detector(sw.LOCAL, extra if wide else None, n, e), pair
            )
            ids = np.array([law])
            controls = {}
            for mode in dt.MODES:
                v, var = p.change(ids, np.array([rate]), mode)
                y = p.counts(v, var)[0]
                if mode == "on":
                    np.testing.assert_allclose(y, counts, atol=2e-9, rtol=0.0)
                    b["detector_error"] = abs(y - counts).max()
                    for name, cut in [
                        ("without_1", (1,)),
                        ("without_low", (1, 2, 3) if not wide else (1, 2)),
                        ("basic", (1, 2, 13, 14, 15, 16)),
                    ]:
                        u = v.copy()
                        u[:, [j in cut for j in packets]] = 0
                        a = p.counts(u)[0]
                        b[name] = a[68, 0] / a[68, 1]
                else:
                    controls[mode] = ea.read(rows, y)
            b["controls"] = controls
    return b


def load(nodes, extra):
    inputs = dt.stamp(sw.LOCAL, extra)
    parts = []
    free = []
    digests = hashlib.sha256()
    for i in range(len(ds.dl.PAIRS)):
        for tag in ("fit", "free"):
            path = nodes / f"{tag}-{i:03d}.npz"
            with np.load(path, allow_pickle=False) as z:
                if int(z["index"]) != i or json.loads(str(z["inputs"])) != inputs:
                    raise ValueError(f"Wrong inputs {path}")
                if tag == "fit":
                    parts.append(
                        (z["rms"], z["rate"], z["trained"], float(z["defect"]))
                    )
                else:
                    free.append(json.loads(str(z["summary"])))
            digests.update(sha(path).encode())
    rms, rate, values, defect = zip(*parts, strict=True)
    y = np.concatenate(values, axis=1)
    if y.shape != (3, len(parts) * len(ds.IDS), 2, 17) or not np.isfinite(y).all():
        raise ValueError("Missing trained values")
    inputs["dual_bounds.py"] = sha(db.__file__)
    bounds = {}
    for n in (34, 36):
        path = nodes / f"limit-{n}.json"
        d = json.loads(path.read_bytes())
        records = d["records"]
        if d["inputs"] != inputs or d["n"] != n or len(records) != len(parts):
            raise ValueError("Incomplete interval run")
        bounds[str(n)] = {
            "sha": sha(path),
            "cells": sum(x["cells"] for x in records),
            "remaining": sum(x["remaining"] for x in records),
            "depth": max(x["depth"] for x in records),
            "gap": min(x["gap"] for x in records),
        }
    info = {
        "inputs": inputs,
        "shards_sha": digests.hexdigest(),
        "bounds": bounds,
        "interval_rows": db.ROWS,
        "defect": max(max(defect), max(x["defect"] for x in free)),
    }
    return info, np.concatenate(rms), np.concatenate(rate), y, free


def distance(pair, energy):
    return abs(np.angle(np.linalg.eigvals(ds.flight(pair, energy)[1]))).min(axis=1)


def summarize(rms, rate, y, free):
    resonance = np.concatenate(
        [distance(pair, 2 * ds.es.HARTREE) < 1e-10 for pair in ds.dl.PAIRS]
    )
    summary = {}
    for name, coupled in [("coupled", True), ("independent", False)]:
        ids = np.flatnonzero(np.tile((ds.MIX != 0) == coupled, len(free)))
        data = summary[name] = {
            "size": len(ids),
            "zero": sum(rate[ids] == 0),
            "best_fit": ids[rms[ids].argmin()],
            "best_rms": min(rms[ids]),
            "two_hartree": resonance[ids].sum(),
        }
        for k, mode in enumerate(dt.MODES):
            a = y[k, ids]
            q = a[:, :, 0]
            r = a[:, :, 1]
            joint = dt.hits(a).all(axis=1)
            ctrl = ((a[:, :, 14] == 25) & (a[:, :, 15] == 28)).all(axis=1)
            keep = a[:, :, 9].min(axis=1)
            test = keep[ctrl]
            data[mode] = {
                "forward": sum(((q >= 0.413) & (q <= 0.429)).all(axis=1)),
                "backward": sum(((r >= 1.92) & (r <= 2.42)).all(axis=1)),
                "joint": ids[joint],
                "joint_resonance": sum(resonance[ids[joint]]),
                "controls": sum(ctrl),
                "joint_controls": ids[joint & ctrl],
                "best_passes": max(keep),
                "best_controlled": max(test),
                "max_gate": a[:, :, 12].min(axis=1).max(),
                "smallest_worst": a[:, :, 10].max(axis=1).min(),
                "smallest_gate": a[:, :, 13].max(axis=1).min(),
                "best_controlled_id": ids[ctrl][test.argmax()],
            }
        records = [item[name] for item in free]
        grid = data["grid"] = {
            k: sum(r[k] for r in records) for k in ("size", "joint", "gate")
        }
        if grid["size"] != len(ids) * len(ds.et.GRID):
            raise ValueError("Incomplete free grid")
        for key in ("worst", "eight", "passes", "both"):

            def loss(x, key=key):
                a = np.array(x["values"])
                if key in ("passes", "both"):
                    return -a[:, 9].min()
                return a[:, 10 if key == "worst" else 13].max()

            grid[key] = min(
                (
                    dict(pair=i, **r["wins"][key])
                    for i, r in enumerate(records)
                    if key in r["wins"]
                ),
                key=loss,
            )
    return summary


def collect(m, extra, hashes, index, rate, complete):
    i, law = divmod(index, len(ds.IDS))
    loop, mix, spin = ds.LAWS[law]
    pair = ds.dl.PAIRS[i]
    out = {
        "pair": i,
        "law": law,
        "ports": [shape._asdict() for shape in pair],
        "loop": ds.es.LOOPS[loop],
        "angle": ds.ANGLES[mix],
        "spin": ds.es.SPINS[spin],
        "rate": rate,
        "distance_at_two_hartree": distance(pair, 2 * ds.es.HARTREE)[law],
        "beams": {},
        "widths": {},
    }

    def ready(n, e, offset=False):
        paths = [
            extra / ar.a.name(n, e, j)
            for j in pool.WIDE
            if offset or j not in ar.laws.SECTORS
        ]
        if not all(p.is_file() for p in paths):
            return False
        for p in paths:
            if p.name not in hashes:
                hashes[p.name] = sha(p)
        if offset:
            name = f"raw-{n}-{e:g}"
            if name not in hashes:
                raw = sw.LOCAL.parent / "beam" / f"n{n}-r40"
                hashes[name] = hashlib.sha256(
                    "".join(sha(raw / f"{e:g}-{j}.json") for j in range(113)).encode()
                ).hexdigest()
        return True

    b = out["beams"]
    for key, (n, e, _, _) in m.beams.items():
        if (complete or e in (100, 54.4, 50, 54)) and ready(n, e):
            b[key] = replay(m, extra, key, i, law, rate)
    for n in (34, 36):
        key = f"{n}-54.4"
        for width in pool.ab.OFFSETS:
            if not all(ready(n, round(54.4 + u, 3), True) for u in (-width, width)):
                continue
            a, c = [replay(m, extra, key, i, law, rate, u) for u in (-width, width)]
            counts = ea.fold(a["counts"], b[key]["counts"], c["counts"])
            out["widths"][f"{n}-{width:g}"] = {
                "left": a["counts"],
                "right": c["counts"],
                "folded": ea.read(m.rows["54.4"], counts),
                "defect": max(a["flux_defect"], c["flux_defect"]),
                "integral_change": max(a["integral_change"], c["integral_change"]),
            }
    if complete:
        keys = ("34-55.4", "34-57", "34-58.6")
        wide = all(k in b for k in keys)
        bands = b if wide else {k: replay(m, None, k, i, law, rate) for k in keys}
        weight = np.array([1.0, 2.0, 1.0]) @ np.array([bands[k]["pair"] for k in keys])
        out["bracket"] = {
            "wide": wide,
            "pairs": [bands[k]["pair"] for k in keys],
            **ar.f.score(ar.f.spin.asymmetry(*weight), m.data["fletcher"]["57"]),
        }
    return out


def audit(nodes, extra):
    result, rms, rate, y, free = load(nodes, extra)
    report = result["search"] = summarize(rms, rate, y, free)
    hashes = result["inputs"]
    for path in (__file__, ea.__file__, pool.__file__, ar.__file__, ar.laws.__file__):
        hashes[Path(path).name] = sha(path)
    c = report["coupled"]
    print("bounds", result["bounds"], "joint", c["on"]["joint"], flush=True)
    m = sw.Model(sw.LOCAL)
    selected = set(map(int, c["on"]["joint"]))
    complete = {
        int(c["best_fit"]),
        int(report["independent"]["best_fit"]),
        int(c["on"]["best_controlled_id"]),
    }
    archive = result["replays"] = {}
    for index in sorted(selected | complete):
        print("replay", index, flush=True)
        a = archive[str(index)] = collect(
            m, extra, hashes, index, rate[index], index in complete or index in selected
        )
        b = a["beams"]
        np.testing.assert_allclose(
            b["34-100"]["training_rms"], rms[index], atol=1e-9, rtol=0.0
        )
        for t, n in enumerate((34, 36)):
            for mode, name in enumerate(dt.MODES):
                v = b[f"{n}-54.4"]
                if mode:
                    v = v["controls"][name]
                z = dt.metrics(m.rows, 54.4, v["prediction"][None])[0]
                np.testing.assert_allclose(
                    z, y[mode, index, t, :14], atol=3e-8, rtol=0.0
                )
            np.testing.assert_array_equal(
                [
                    b[f"{n}-100"]["training_passes"],
                    b[f"{n}-50"]["priority"]["passes"],
                    b[f"{n}-54"]["priority"]["passes"],
                ],
                y[0, index, t, 14:],
            )
    return result


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("nodes", type=Path)
    p.add_argument("extra", type=Path)
    p.add_argument("output", type=Path)
    args = p.parse_args()
    save(args.output, jsonable(audit(args.nodes, args.extra)))
