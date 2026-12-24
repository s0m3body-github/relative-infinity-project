"""Audit the local exchange search against the historical hydrogen detector."""

from simulator.job_budget import enter

if __name__ == "__main__":
    enter(exclusive=True)

import argparse
import json
from pathlib import Path

import numpy as np
from scipy.spatial import cKDTree

from . import pattern_bounds as pb
from . import pattern_pool as pool
from . import pattern_spin as ps
from . import pattern_sweep as sw
from .data import save, sha
from .g_return import jsonable


def frontier(constraints, pairs, scale, low, high):
    """Feasible lower and separating upper bounds for the ratio of accumulated counts."""

    def solve(h):
        c = (pairs[:, :, 0] - h * pairs[:, :, 1]) / scale
        return np.concatenate([constraints, c[:, :, None]], axis=-1)

    if sum(pairs[:, :, 1].min(axis=0)) <= 0:
        raise ValueError("Nonpositive possible denominator")
    a = pool.pm.optimize(solve(low))
    b = pool.pm.optimize(solve(high))
    if a["value"] <= 0 or b["upper"] >= 0:
        raise ArithmeticError("Bracket invalid")
    while high - low > 3e-6:
        mid = (low + high) / 2
        r = pool.pm.optimize(solve(mid))
        if r["upper"] < -1e-8:
            high, b = mid, r
        elif r["value"] >= 0:
            low, a = mid, r
        else:
            break
    w = np.round(b["dual"], 12)
    maxima = (solve(high) @ w).max(axis=0)
    if min(w) < 0 or sum(maxima) >= -1e-9:
        raise ArithmeticError("Weak numerical margin")
    mix = a["mixture"]
    pool.couple(mix)
    matrix = solve(low)
    if min(sum(matrix[i, s] * p for i, s, p in mix)) < -1e-9:
        raise ArithmeticError("Invalid lower bound")
    return {
        "low": low,
        "high": high,
        "maxima": maxima,
        "weights": w,
        "mixture": mix,
        "scale": scale,
    }


def bound20(work, model, joint):
    result = {}
    for n in (34, 36):
        path = work / f"transfer-{n}.npz"
        if sha(path) != joint["files"][path.name]:
            raise ValueError("Changed transfer data")
        with np.load(path) as a:
            y = a["values"].reshape(-1, 2, 67)[:, :, 25:53]
        x = pool.load(work / f"mix-wide-{n}.npz", pool.pm, n, True)
        rows = model.rows["54.4"]
        v = pool.cube(x, rows)
        t = pool.cube(
            np.stack((y, np.broadcast_to(pool.pm.WEIGHT[:, None], y.shape)), axis=-1),
            model.rows["50"],
        )
        cuts = (
            [(54, 0), (77, 0), (87, 0)]
            if n == 34
            else [(15, 1), (48, 0), (54, 0), (65, 0), (67, 0), (77, 0)]
        )
        ids = [9, 18, 23]
        if not (
            all(rows[i]["priority"] for i, k in cuts)
            and all(model.rows["50"][i]["priority"] for i in ids)
        ):
            raise ValueError("Uncalibrated test")
        c = np.stack(
            [v[:, :, i, k] for i, k in cuts] + [t[:, :, i, 1] for i in ids], axis=2
        )
        r = frontier(c, x[:, :, 96], 0.008 * x[64, :, 96, 1].sum(), 0.15, 0.413)
        r["edges"] = (
            [("54.4", i, k) for i, k in cuts]
            + [("50", i, 1) for i in ids]
            + [("54.4", 96, 0)]
        )
        result[str(n)] = r
        print(n, r["low"], r["high"], r["maxima"], flush=True)
    return result


def within(x, lower, upper):
    lo, hi = np.array(lower), np.array(upper)
    ids = np.isfinite(hi)
    span = (hi - lo)[ids]
    a = ((lo[ids] + hi[ids]) / 2 - x[:, 0][:, ids]) / span
    b = x[:, 1][:, ids] / span
    pairs = cKDTree(a).sparse_distance_matrix(
        cKDTree(b), 0.500000001, p=np.inf, output_type="ndarray"
    )
    i, j = pairs["i"], pairs["j"]
    y = x[i, 0] + x[j, 1]
    ok = ((y >= lo) & (y <= hi)).all(axis=1)
    return set(zip(i[ok], j[ok], strict=True))


def spins(work):
    d = pb.Detector(sw.LOCAL)
    c, e, _ = ps.tests(d)
    result = {}
    for kind in ("basic", "wide"):
        data = {}
        sets = []
        record = result[kind] = {}
        for n in (34, 36):
            path = work / f"{kind}-{n}.npz"
            x = data[n] = pool.load(path, ps, n, kind == "wide")
            matches = within(x[:, :, : len(pb.ROWS)], d.lower, d.upper)
            sets.append(matches)
            i, j = np.array(sorted(matches)).T
            record[str(n)] = {
                "source": sha(path),
                "matches": len(matches),
                "extra_passes": int(((x[i, 0] + x[j, 1]) @ c.T >= e).all(axis=1).sum()),
            }
        pairs = sorted(sets[0] & sets[1])
        i, j = np.array(pairs).T
        record.update(
            shared=len(pairs),
            pairs_per_target=len(data[34]) ** 2,
            positive=sum(
                pool.decode(a)[1] >= 0 and pool.decode(b)[1] >= 0 for a, b in pairs
            ),
        )
        for n, x in data.items():
            s, p, _ = np.split((x[i, 0] + x[j, 1])[:, len(pb.ROWS) :], 3, axis=1)
            record[str(n)]["joint_max"] = {
                f"R{a}": max(s[:, k] / p[:, k]) for k, a in enumerate(pb.ANGLES)
            }
            record[str(n)]["joint_max"]["P20/P70"] = max(
                p[:, 0] / p[:, pb.ANGLES.index(70)]
            )
    return result


def intervals(work):
    results = {}
    code = {**sw.source(), "pattern_bounds.py": sha(pb.__file__)}
    for kind in ("check", "extended"):
        for n in (34, 36):
            extra = work / "extra" if kind == "extended" else None
            expected = {
                sw.ar.a.name(n, 54.4, j)
                for j in (pool.WIDE if extra else sw.ar.laws.SECTORS)
            }
            table = {}
            inputs = {}
            for host in ("brain", "brain-d1", "brain-d2"):
                path = work / host / f"{kind}-{n}.json"
                r = json.loads(path.read_bytes())
                inputs[host] = sha(path)
                if (
                    r["code"] != code
                    or set(r["packets"]) != expected
                    or set(table) & set(r["results"])
                ):
                    raise ValueError(f"Inconsistent input {path}")
                for name, digest in r["packets"].items():
                    p = sw.LOCAL / name
                    if sha(p if p.exists() else extra / name) != digest:
                        raise ValueError(name)
                table.update(r["results"])
            if set(table) != set(map(str, range(len(sw.LAWS)))):
                raise ValueError("Missing bounds")
            d = pb.Detector(sw.LOCAL, extra, n)
            retries = {}
            for i, b in table.items():
                if b["open"]:
                    b = table[i] = retries[i] = d.check(sw.LAWS[int(i)], depth=36)
                if (
                    b["open"]
                    or abs(sum(b["widths"]) - 1) > 1e-12
                    or min(b["widths"]) < 0
                    or b["clearance"] <= 0
                ):
                    raise ArithmeticError("Unresolved strength interval")
            results[f"{kind}-{n}"] = {
                "sources": inputs,
                "retries": retries,
                "closed": len(table),
                "cells": sum(b["cells"] for b in table.values()),
                "depth": max(b["level"] for b in table.values()),
                "minimum": min(b["clearance"] for b in table.values()),
            }
            print(kind, n, len(retries), results[f"{kind}-{n}"]["minimum"], flush=True)
    return results


def calibrated(work, model):
    stamp = sw.source()
    cases = []
    fits = []
    digests = []
    for i, law in enumerate(sw.LAWS):
        p = work / f"rules/rule-{i:04d}.json"
        row = json.loads(p.read_bytes())
        if row["index"] != i or row["law"] != law._asdict() or stamp != row["stamp"]:
            raise ValueError(p)
        digests.append(sha(p))
        signed, positive = [row["fits"][k] for k in ("signed", "positive")]
        if not signed[1] or positive[1] not in (0, signed[1]) or positive[1] < 0:
            raise ValueError("Unexpected calibration alternatives")
        fits.append([*signed, *positive])
        beams = row["predictions"]["signed"]["beams"]
        if (
            beams.keys() != model.beams.keys()
            or max(b["flux_defect"] for b in beams.values()) >= 1e-7
        ):
            raise ValueError("Failed wave controls")
        ok = True
        for n in (34, 36):
            for e in (50, 100):
                y = beams[f"{n}-{e}"]["prediction"]
                ok &= all(
                    r["lower"] <= v <= r["upper"]
                    for r, v in zip(model.rows[str(e)][: 25 if e == 100 else 28], y)
                )
            for e in sw.ar.a.SPIN:
                b = beams[f"{n}-{e:g}"]
                ok &= max(abs(b[k]) for k in ("rev", "combined")) <= 2
        y = np.array([beams[f"{n}-54.4"]["prediction"] for n in (34, 36)])
        cases.append((ok, y))
    y = np.array([q for ok, q in cases])
    valid = np.array([ok for ok, q in cases])
    if not np.all(np.isfinite(y)):
        raise ArithmeticError("Invalid data")
    delays = {}
    for s in sw.pe.SLOW[1:]:
        pairs = [
            (i, sw.LAWS.index(law._replace(slow=0)))
            for i, law in enumerate(sw.LAWS)
            if law.slow == s and law.mode != "store"
        ]
        delta = np.array([abs(y[i, :, 96] - y[j, :, 96]) for i, j in pairs])
        k, t = np.unravel_index(delta.argmax(), delta.shape)
        delays[str(s)] = {
            "count": len(pairs),
            "max_h20": delta[k, t],
            "pair": pairs[k],
            "target": (34, 36)[t],
        }
    selected = {}
    for i in [150, 176, 177, 269, 604, 731]:
        law = sw.LAWS[i]
        trial = model.fit(law)["signed"]
        np.testing.assert_allclose(trial, fits[i][:2], atol=2e-6, rtol=0.0)
        direct = model.predict(law, fits[i][1], details=True)
        remote = json.loads((work / f"rules/rule-{i:04d}.json").read_bytes())[
            "predictions"
        ]["signed"]
        for k, r in remote["beams"].items():
            b = direct["beams"][k]
            for name in ("prediction", "pair", "asymmetry", "rev", "combined"):
                if name in r:
                    np.testing.assert_allclose(r[name], b[name], atol=2e-9, rtol=0)
            if k.endswith("-54.4"):
                b["james_signed"] = (b["prediction"][105] - 2.13) / 0.213
        selected[str(i)] = {"law": law._asdict(), "refit": trial, **direct}
    return {
        "code": stamp,
        "files": digests,
        "fits": fits,
        "retained": np.flatnonzero(valid),
        "delays": delays,
        "nonnegative": sum(f[1] >= 0 for f in fits),
        "selected": selected,
        "best_worse_target": {
            str(k): [int(y[:, :, k].min(axis=1).argmax()), y[:, :, k].min(axis=1).max()]
            for k in (96, 68, 105)
        },
        "individual_max": {str(k): y[:, :, k].max(axis=0) for k in (96, 68, 105)},
        "retained_max": {str(k): y[valid, :, k].max(axis=0) for k in (96, 68, 105)},
    }


def recover(work, model, wide, joint):
    result = {}
    for name in joint["checks"]:
        case = wide["cases"][name]
        scores = result[name] = {}
        for e in ("54.4", "50", "100", "54", "16.5"):
            for n in ("34", "36"):
                key = n + "-" + e
                r = pool.replay(model, work / "extra", key, case["mixture"])
                scores[key] = r
                if e == "16.5":
                    continue
                q = (case["beams"][n] if e == "54.4" else joint["checks"][name][key])[
                    "prediction"
                ]
                np.testing.assert_allclose(
                    r["prediction"][: len(q)], q, atol=2e-9, rtol=0
                )
                if e == "54.4" and r["priority"]["passes"] != 64:
                    raise ArithmeticError("Failed fitted reading")
        print(name, "replayed", flush=True)
    return result


def audit(work):
    model = sw.Model(sw.LOCAL)

    def read(name):
        return json.loads((work / f"{name}.json").read_bytes())

    wide = read("pool-wide")
    basic = read("pool-basic")
    joint = read("joint")
    for item in (wide, basic):
        for name, digest in item["sources"].items():
            if sha(work / name) != digest:
                raise ValueError(name)
    return {
        "calibration": calibrated(work, model),
        "interval": intervals(work),
        "spins": spins(work),
        "mixtures": {"wide": wide, "basic": basic, "joint": joint},
        "frontier": bound20(work, model, joint),
        "direct": recover(work, model, wide, joint),
    }


def decode_fine(i):
    k, j = divmod(i, 257)
    return ps.SHARED[k], j / 128 - 1


def refined(work, model, report):
    """Repeat the narrowest comparisons and check every intermediate strength."""
    from . import pattern_refine as pr

    rows = (
        model.rows["54.4"]
        + model.rows["100"][:25]
        + model.rows["50"]
        + model.rows["54"]
    )
    tags = report["mixtures"]["joint"]["labels"]
    joint = report["mixtures"]["joint"]
    result = {"sources": {}, "individual": {}, "cases": {}}
    mats = []
    for n in (34, 36):
        path = work / f"refine-{n}.npz"
        result["sources"][path.name] = sha(path)
        with np.load(path, allow_pickle=False) as data:
            if data["source"] != sha(pr.__file__) or data["n"] != n:
                raise ValueError("Wrong midpoint archive")
            np.testing.assert_array_equal(data["ids"], ps.SHARED)
            np.testing.assert_array_equal(data["grid"], pr.MID)
            new = data["values"]
        path = work / f"transfer-{n}.npz"
        if sha(path) != joint["files"][path.name]:
            raise ValueError("Wrong excitation data")
        with np.load(path) as a:
            y = a["values"].reshape(-1, 2, 67)
        x = pool.load(work / f"mix-wide-{n}.npz", pool.pm, n, True)
        a = np.empty((len(ps.SHARED), 257, 2, len(rows), 2))
        a[:, 1::2] = new
        a[:, ::2, :, :106] = x.reshape(-1, 129, 2, 106, 2)
        a[:, ::2, :, 106:, 0] = y.reshape(-1, 129, 2, 67)
        a[:, ::2, :, 106:, 1] = pool.pm.WEIGHT[:, None]
        data = a.reshape(-1, 2, len(rows), 2)
        del x, new, y
        scale = np.array([(r["upper"] - r["lower"]) / 2 for r in rows]) * data[
            128, :, :, 1
        ].sum(axis=0)
        m = pool.pm.tests(data, rows) / scale[:, None]
        mats.append(m)
        edges = report["frontier"][str(n)]["edges"]
        cuts = np.stack(
            [m[:, :, tags.index([e, i]), k] for e, i, k in edges[:-1]], axis=-1
        )
        individual = frontier(cuts, data[:, :, 96], scale[96], 0.15, 0.6)
        mix = individual["mixture"]
        predicted = sum(data[i, s] * w for i, s, w in mix)
        signal = predicted[:, 0] / predicted[:, 1]
        direct = {}
        for atom in (34, 36):
            for e in ("50", "54.4"):
                key = f"{atom}-{e}"
                trial = pool.replay(
                    model, work / "extra", key, mix, decoder=decode_fine
                )
                if atom == n:
                    ids = [i for i, (tag, _) in enumerate(tags) if tag == e]
                    np.testing.assert_allclose(
                        trial["prediction"], signal[ids], atol=2e-9, rtol=0.0
                    )
                direct[key] = trial
        individual["replay"] = direct
        individual["components"] = [(*decode_fine(i), s, w) for i, s, w in mix]
        result["individual"][str(n)] = individual
        print(n, individual["low"], individual["high"], flush=True)
        del data, a
    for extra in ("50", "54", "100", "all"):
        ids = [
            i
            for i, (tag, k) in enumerate(tags)
            if (tag in ("54.4", extra) or extra == "all") and rows[i]["priority"]
        ]
        if extra == "all":
            ids = [i for i in ids if rows[i]["angle"] not in (10, 140, None)]
        matrix = np.concatenate(
            [m[:, :, ids].reshape(len(m), 2, -1) for m in mats], axis=-1
        )
        labels = [(n, *tags[i], k) for n in (34, 36) for i in ids for k in (0, 1)]
        sol = pool.pm.optimize(matrix)
        b = result["cases"][extra] = {"value": sol["value"], "upper": sol["upper"]}
        if sol["upper"] < 0:
            w = np.round(sol["dual"], 12)
            maxima = (matrix @ w).max(axis=0)
            if min(w) < 0 or sum(maxima) > -1e-8:
                raise ArithmeticError("Unresolved mixture")
            b.update(
                maxima=maxima,
                terms=[
                    (*label, q) for label, q in zip(labels, w, strict=True) if q > 0
                ],
            )
        else:
            mix = sol["mixture"]
            pool.couple(mix)
            if min(sum(matrix[i, s] * p for i, s, p in mix)) <= 0:
                raise ArithmeticError("Mixture failed")
            b.update(mixture=mix)
        print(extra, b["value"], b["upper"], flush=True)
        del matrix
    return result


def completion(work, report):
    if report["calibration"]["code"] != sw.source():
        raise ValueError("Different source")
    model = sw.Model(sw.LOCAL)
    report["refined"] = refined(work, model, report)
    report["extra"] = {
        p.name: sha(p)
        for p in sorted((work / "extra").glob("n3?-*-j*.npz"))
        if p.name.split("-")[1] in ("50", "54", "54.4", "100", "16.5")
    }
    report["source"] = {
        p.name: sha(p) for p in sorted(Path(__file__).parent.glob("pattern_*.py"))
    }
    return report


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("work", type=Path)
    p.add_argument("output", type=Path)
    p.add_argument(
        "--refine", type=Path, help="Expand the existing audit using the half-step grid"
    )
    args = p.parse_args()
    report = (
        completion(args.work, json.loads(args.refine.read_bytes()))
        if args.refine
        else audit(args.work)
    )
    save(args.output, jsonable(report))
