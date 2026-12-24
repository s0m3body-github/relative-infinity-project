"""Verify node records and replay storage candidates through the archived detector."""

from simulator.job_budget import enter

if __name__ == "__main__":
    enter(exclusive=True)

import argparse
import hashlib
import json
from pathlib import Path

import numpy as np

from . import echo_bounds as eb
from . import echo_contrast as ec
from . import echo_pair as ep
from . import echo_subset as sub
from . import echo_trials as et
from . import pattern_pool as pool
from .data import save, sha
from .g_return import jsonable

es = et.es
sw = es.sw
ar = sw.ar
HIT = 4796


def fold(left, mid, right):
    x = (left + 2 * mid + right) / 4
    if not np.all(np.isfinite(x)) or np.any(x[:, 1] <= 0):
        raise ValueError("Invalid beam counts")
    return x


def read(rows, counts):
    if min(counts[:, 1]) <= 0:
        raise ValueError("Nonpositive denominator")
    b = pool.score(rows, counts[:, 0] / counts[:, 1])
    if len(rows) == 106:
        b.update(james_signed=(b["prediction"][105] - 2.13) / 0.213, counts=counts)
    return b


def replay(model, extra, key, index, rate, offset=0, wide=False):
    n, e, packets, det = model.beams[key]
    energy = round(e + offset, 3)
    if offset and e != 54.4:
        raise ValueError("Unexpected beam")
    if offset or wide:
        packets = pool.pb.packets(
            extra if offset else sw.LOCAL,
            extra,
            n,
            energy,
            pool.WIDE if wide else ar.laws.SECTORS,
        )
    i, l = divmod(index, len(et.LOOP))
    shape = es.SHAPES[i]
    proj = {j: es.projection(w, shape, j) for j, w in packets.items()}
    f, r = et.factors(
        shape,
        np.array([x[1] for x in proj.values()]),
        energy,
        et.LOOP[[l]],
        et.SPIN[[l]],
        np.array([rate]),
    )
    delta = {
        j: (f[:, h, :, None] - 1) * v[0][None] for h, (j, v) in enumerate(proj.items())
    }
    defect = max(
        np.max(abs((abs(w["start"] + delta[j]) ** 2).sum(axis=-1) - 1))
        for j, w in packets.items()
    )
    if not defect < 1e-7:
        raise ArithmeticError("Unbalanced scattering")
    if det is None:
        return dict(
            flux_defect=defect,
            **ar.fletcher(e, packets, delta, model.ions[key], model.data["fletcher"]),
        )
    run = (
        pool.ab.orbital_shape.raw_target(n, energy, sw.LOCAL.parent / "beam")
        if offset
        else det.run
    )
    d = pool.Readout(n, energy, run, packets, det.det)
    counts = d.counts(delta)
    rows = model.rows[f"{e:g}"]
    b = read(rows, counts)
    b.update(flux_defect=defect, integral_change=d.spread)
    if e == 100:
        b.update(
            training_passes=sum(abs(b["signed"][:25]) <= 1),
            training_rms=np.mean((2 * b["signed"][:25]) ** 2) ** 0.5,
        )
    if e == 54.4 and not offset and n != 12:
        b["third"] = ar.third_shell(n, packets, delta)
        p = et.search.Detector(sw.LOCAL, extra if wide else None, n, e).profile(shape)
        fast = p.counts(f)[0]
        np.testing.assert_allclose(fast, counts, atol=2e-9, rtol=0.0)
        b.update(
            max_count_change=abs(fast - counts).max(),
            erased=read(rows, p.counts(r, True)[0]),
        )
    return b


def sensitivity(d, index, rate):
    i, l = divmod(index, len(et.LOOP))
    p = d.profile(es.SHAPES[i])
    f, r = et.factors(
        p.shape, p.activity, 54.4, et.LOOP[[l]], et.SPIN[[l]], np.array([rate])
    )
    waves = list(d.packets)
    keep = set(waves)
    groups = {
        "none": set(),
        "all": keep,
        "basic": keep & set(ar.laws.SECTORS),
        "low_added": keep & set(range(1, 13)),
        "high_added": keep & set(range(3, 17)),
    }
    for j in waves:
        groups[f"without_{j}"] = keep - {j}
        if j in (1, 2):
            groups[f"add_{j}"] = groups["basic"] | {j}
    result = {}
    for name, g in groups.items():
        z = np.where(np.array([j in g for j in waves])[None, :, None], f, 1.0)
        counts = p.counts(z)[0]
        s, t = counts[68]
        result[name] = {
            "s": s,
            "p": t,
            "ratio": s / t,
            "h20": counts[96, 0] / counts[96, 1],
            "sum100": counts[8, 0],
        }
    result["deposit"] = (1 - r[0] ** 2) * p.deposit
    result["prompt"] = r[0]
    return result


def summarize(data):
    data = sorted(data, key=lambda d: d["i"])
    if [d["i"] for d in data] != list(range(len(es.SHAPES))):
        raise ValueError("Incomplete shards")
    rms = np.concatenate([d["rms"] for d in data])
    rate = np.concatenate([d["rate"] for d in data])
    y = np.concatenate([d["trained"] for d in data], axis=1)
    if (
        y.shape != (2, len(es.SHAPES) * len(et.LOOP), 2, et.COLUMNS)
        or not np.isfinite(y).all()
    ):
        raise ValueError("Invalid training")
    best = rms.argmin()
    info = {
        "cases": len(rate),
        "off": sum(rate == 0),
        "best_index": best,
        "best_rms": rms[best],
        "grid_size": sum(d["grid"]["count"] for d in data),
        "defect": max(d["defect"] for d in data),
    }
    for k, name in enumerate(("coherent", "erased")):
        a = y[k]
        h = ((a[:, :, 0] >= 0.413) & (a[:, :, 0] <= 0.429)).all(axis=1)
        b = ((a[:, :, 1] >= 1.92) & (a[:, :, 1] <= 2.42)).all(axis=1)
        controls = ((a[:, :, 10] == 25) & (a[:, :, 11] == 28)).all(axis=1)
        info[name] = {
            "h20": sum(h),
            "ratio": sum(b),
            "both": np.flatnonzero(h & b),
            "controls": sum(controls),
            "best_passes": a[:, :, 7].min(axis=1).max(),
            "smallest_worst": a[:, :, 8].max(axis=1).min(),
            "grid": {
                key: fn(d["grid"][key][k] for d in data)
                for key, fn in [
                    ("joint", sum),
                    ("passes", max),
                    ("paired_passes", max),
                    ("minimum", min),
                ]
            },
        }
    return info, rms, rate, y


def evaluate(model, extra, wide, index, rate, trained=None):
    i, l = divmod(index, len(et.LOOP))
    keys = [
        key
        for key, (n, e, _, _) in model.beams.items()
        if not wide or e in (16.5, 50, 54, 54.4, 100, 57) or (n != 12 and e == 30)
    ]
    beams = {key: replay(model, extra, key, index, rate, wide=wide) for key in keys}
    b = {
        "index": index,
        "shape": es.SHAPES[i]._asdict(),
        "loop": es.LOOPS[et.LOOP[l]],
        "spin": es.SPINS[et.SPIN[l]],
        "rate": rate,
        "beams": beams,
    }
    if not wide:
        pair = np.array([1.0, 2.0, 1.0]) @ np.array(
            [beams[k]["pair"] for k in ("34-55.4", "34-57", "34-58.6")]
        )
        b["bracket"] = ar.f.score(
            ar.f.spin.asymmetry(*pair), model.data["fletcher"]["57"]
        )
    if trained is not None:
        for t, n in enumerate((34, 36)):
            c = beams[f"{n}-54.4"]
            for m, row in enumerate((c, c["erased"])):
                r = row["priority"]
                np.testing.assert_allclose(
                    np.r_[row["prediction"][et.HOT], r["passes"], r["worst"], r["rms"]],
                    trained[m, t, :10],
                    atol=2e-8,
                    rtol=0.0,
                )
            np.testing.assert_allclose(
                [
                    beams[f"{n}-100"]["training_passes"],
                    beams[f"{n}-50"]["priority"]["passes"],
                    beams[f"{n}-54"]["priority"]["passes"],
                    beams[f"{n}-54"]["priority"]["worst"],
                ],
                trained[0, t, 10:],
                atol=2e-8,
                rtol=0.0,
            )
    return b


def stamp(path, inputs, hashes):
    data = json.loads(path.read_bytes())
    if data["inputs"] != inputs:
        raise ValueError(f"Different inputs in {path}")
    hashes[path.name] = sha(path)
    return data


def verify_pair(data, n):
    a = data["result"]
    expected = len(es.SHAPES) * len(ep.RATE)
    if data["n"] != n or a["per_spin"] != expected or a["pairs"] != expected**2:
        raise ValueError("Incomplete independent spin search")
    return a


def compact(data, n, sizes=sub.SIZES):
    r = data["records"]
    if data["n"] != n or len(r) != len(es.SHAPES) or any(len(row) != 9 for row in r):
        raise ValueError("Incomplete subset test")
    entries = [x for row in r for x in row]
    return {
        "first_closed": {
            str(k): sum(x["size"] == k and x["unresolved"] == 0 for x in entries)
            for k in sizes
        },
        "remaining": sum(x["unresolved"] for x in entries),
        "smallest_gap": min(x["gap"] for x in entries if x["gap"] is not None),
        "hit": [
            x["size"] if x["unresolved"] == 0 else None for x in r[HIT // len(et.LOOP)]
        ],
    }


def contrast(data, n):
    return compact(data, n, tuple(len(rows) + 1 for rows in ec.PANELS))


def widths(result, model, extra, n, wide, rate):
    key = f"{n}-54.4"
    mid = (result["same_strength"] if wide else result["cases"]["basic"]["hit"])[
        "beams"
    ][key]
    waves = pool.WIDE if wide else ar.laws.SECTORS
    for width in pool.ab.OFFSETS:
        energies = [round(54.4 + t, 3) for t in (-width, width)]
        paths = [extra / ar.a.name(n, e, j) for e in energies for j in waves]
        name = f"{'wide' if wide else 'basic'}-{n}-{width:g}"
        if not all(p.is_file() for p in paths):
            result["missing"].append(name)
            continue
        x = result["beam"][name] = {}
        result["files"].update({p.name: sha(p) for p in paths})
        for side, offset, e in zip(
            ("left", "right"), (-width, width), energies, strict=True
        ):
            raw = sw.LOCAL.parent / "beam" / f"n{n}-r40"
            files = [raw / f"{e:g}-{j}.json" for j in range(113)]
            result["files"][f"n{n}-{e:g}-raw"] = hashlib.sha256(
                "".join(sha(p) for p in files).encode()
            ).hexdigest()
            x[side] = replay(model, extra, key, HIT, rate, offset, wide)
        x["folded"] = read(
            model.rows["54.4"],
            fold(x["left"]["counts"], mid["counts"], x["right"]["counts"]),
        )


def audit(work, extra):
    model = sw.Model(sw.LOCAL)
    hashes = {
        Path(p).name: sha(p)
        for p in (
            __file__,
            pool.__file__,
            ar.__file__,
            pool.pb.__file__,
            ar.laws.__file__,
        )
    }
    result = {
        "files": hashes,
        "cases": {},
        "interval_rows": eb.ROWS,
        "subset_order": sub.ORDER,
        "contrast_rows": ec.PANELS,
        "missing": [],
        "measurements": str(sw.RECORD),
    }
    for kind in ("basic", "wide"):
        wide = kind == "wide"
        inputs = et.stamp(sw.LOCAL, extra if wide else None)
        hashes.update(inputs)
        data = []
        for shard in range(2):
            data += stamp(work / f"echo-{kind}-{shard}.json", inputs, hashes)["records"]
        info, rms, rates, y = summarize(data)
        result["cases"][kind] = info
        info["interval"] = {}
        info["spin_pairs"] = {}
        info["subset"] = {}
        info["contrast"] = {}
        bounds = {**inputs, "echo_bounds.py": sha(eb.__file__)}
        hashes["echo_bounds.py"] = bounds["echo_bounds.py"]
        for n in (34, 36):
            for module, label, verify in (
                (ep, "pair", verify_pair),
                (sub, "subset", compact),
                (ec, "contrast", contrast),
            ):
                p = Path(module.__file__)
                hashes[p.name] = sha(p)
                item = stamp(
                    work / f"{label}-{kind}-{n}.json",
                    {**bounds, p.name: hashes[p.name]},
                    hashes,
                )
                info["spin_pairs" if module is ep else label][str(n)] = verify(item, n)
            r = stamp(work / f"limit-{kind}-{n}.json", bounds, hashes)
            arr = [t for a in r["records"] for g in a for t in g]
            if len(arr) != 9 * len(es.SHAPES):
                raise ValueError("Incomplete bounds")
            info["interval"][str(n)] = {
                "boxes": sum(t["cells"] for t in arr),
                "depth": max(t["depth"] for t in arr),
                "remaining": sum(t["remaining"] for t in arr),
                "smallest_gap": min(t["clearance"] for t in arr),
            }
        for name, index in (("hit", HIT), ("best", info["best_index"])):
            b = info[name] = evaluate(
                model, extra, wide, index, rates[index], y[:, index]
            )
            np.testing.assert_allclose(
                b["beams"]["34-100"]["training_rms"], rms[index], atol=1e-10, rtol=0.0
            )
        print(kind, info["coherent"], flush=True)
    rate = result["cases"]["basic"]["hit"]["rate"]
    result["same_strength"] = evaluate(model, extra, True, HIT, rate)
    result["waves"] = {}
    result["beam"] = {}
    for n in (34, 36):
        key = f"{n}-54.4"
        d = et.search.Detector(sw.LOCAL, extra, n, 54.4)
        w = result["waves"][str(n)] = sensitivity(d, HIT, rate)
        np.testing.assert_allclose(
            w["all"]["ratio"],
            result["same_strength"]["beams"][key]["prediction"][68],
            atol=1e-10,
            rtol=0.0,
        )
        for wide in (False, True):
            widths(result, model, extra, n, wide, rate)
    return result


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("work", type=Path)
    p.add_argument("extra", type=Path)
    p.add_argument("out", type=Path)
    args = p.parse_args()
    save(args.out, jsonable(audit(args.work, args.extra)))
