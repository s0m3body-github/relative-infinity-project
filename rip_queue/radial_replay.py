"""Audit all six-energy fits before exposing withheld beams and angles."""

import argparse
from collections import defaultdict, Counter
import json
import numpy as np
from quantum.electron_current.collision_light.records import detector_stokes
from . import (
    radial_phase as rp,
    radial_mixing as mix,
    radial_extension as ext,
    radial_reduction as red,
)
from .radial_inputs import ROOT
from .interior_detector import observables
from .exit_phase import rotate
from .backward_ladder import values
from .g_return import polarimeter, jsonable
from .data import save, sha

PROGRAMS = {
    "diagonal": (rp, 16, 120),
    "mixing": (mix, 8, 120),
    "extension": (ext, 16, 240),
    "reduction": (red, 8, 180),
}


def read(root, name):
    module, repeats, steps = PROGRAMS[name]
    rows = []
    digest = sha(root / "inputs.json")
    files = {}
    for i in (0, 1):
        p = root / f"{name}-{i}.jsonl"
        files[p.name] = sha(p)
        records = [json.loads(line) for line in p.read_bytes().splitlines()]
        for record, job in zip(
            records, module.jobs(None, i, repeats, steps), strict=True
        ):
            keys = {
                "diagonal": ("law", "family", "index"),
                "mixing": ("law", "family", "index", "mode"),
                "extension": ("index",),
                "reduction": ("count",),
            }[name]
            if (
                record["inputs"] != digest
                or tuple(record[k] for k in (*keys, "fold", "seed", "steps")) != job[1:]
            ):
                raise ValueError(f"Unmatched trial in {p}")
            if name == "extension" and (
                record["law"],
                record["family"],
                record["extended"],
            ) != (ext.DOMAINS[record["index"]][0], "spin", True):
                raise ValueError("Wrong extension")
            if name == "reduction" and (
                record["law"],
                record["family"],
                record["index"],
                record["mode"],
            ) != ("sheet", "spin", 2, 2):
                raise ValueError("Changed reduction model")
            rows.append(record)
    return rows, files


def choose(fits):
    # Unknown angles and beams cannot affect the ordering.
    qualified = [f for f in fits if f["training"]["worst"] <= 1.0]

    def order(f):
        p = f["coefficients"]
        stats = f["training"]
        if qualified:
            return len(p), np.linalg.norm(p), stats["worst"], stats["rms"]
        return stats["worst"], stats["rms"]

    return min(qualified or fits, key=order)


def batch(b, x):
    phases = np.exp(1j * (x @ b.phase.T)) - 1
    amp = b.base + (phases @ b.basis.T).reshape(len(x), *b.base.shape)
    table = []
    for i in range(len(b.angles)):
        d = observables(amp[:, i], b.speed[i])
        d["P1"], d["P2"], d["P3"] = detector_stokes(
            2 * d["lam"] - 1, -2 * np.sqrt(2) * d["real"], 2 * np.sqrt(2) * d["imag"]
        )
        table.append(d)
    return np.column_stack(
        [table[i][b.channels[j]] for i, j in zip(*b.ix, strict=True)]
    )


def model(path, key, f, last=None):
    if last is None:
        last = ext.LAST if f.get("extended") else rp.LAST
    if "count" in f:
        return red.prepare(path, key, f["count"], last)
    if f.get("extended"):
        return ext.prepare(path, key, f["index"], last)
    fields = (path, key, f["law"], f["family"], f["index"])
    if "mode" in f:
        return mix.prepare(*fields, f["mode"], last)
    return rp.prepare(*fields, last)


def masks(b, key, fold, name):
    train = (red.select if name == "reduction" else ext.select)(b, key, fold)
    held = (
        (b.mask & ~train) if key.split("-")[0] in ("34", "36") else np.zeros_like(train)
    )
    return train, held


def direct(path, key, f, last=None):
    d = rp.source(path)[key]
    b = model(path, key, f, last)
    x = np.array(f["coefficients"])
    angles = b.phase @ x
    if "mode" in f:
        r, flux = mix.apply(
            d["run"], d["energy"], b.names, angles, mix.ANGLES[f["mode"]]
        )
    else:
        r = rotate(d["run"], d["energy"], b.names, angles)
        flux = None
    detector, y = values(r, d["energy"], d["rows"])
    raw = polarimeter(r) if d["energy"] == 54.4 else []
    y = np.r_[y, [q["prediction"] for q in raw]]
    defect = max(abs(y - b.evaluate(x)[0]))
    if not np.isfinite(defect) or defect > 1e-8:
        raise ArithmeticError("Direct detector disagrees with fitted waves")
    err = (y - b.obs) / np.where(y >= b.obs, b.above, b.below)
    stats = dict(
        predictions=y,
        signed=err,
        defect=defect,
        flux_change=flux,
        max_angle=max(abs(angles)),
        primary=rp.summary(err[b.mask]),
        all_rows=rp.summary(err),
    )
    if raw:
        stats.update(at_10=detector[10], at_140=detector[140])
    return stats


def audit(path, name, rows):
    groups = defaultdict(list)
    for i, r in enumerate(rows):
        groups[
            tuple(r.get(k) for k in ("mode", "index", "count", "law", "family"))
        ].append(i)
    checks = defaultdict(list)
    scores = {}
    for key in rp.source(path):
        actual = None
        for ids in groups.values():
            b = model(path, key, rows[ids[0]])
            x = np.array([rows[i]["coefficients"] for i in ids])
            y = batch(b, x)
            if actual is None:
                actual = np.empty((len(rows), y.shape[1]))
            actual[ids, :] = (y - b.obs) / np.where(y >= b.obs, b.above, b.below)
        if not np.all(np.isfinite(actual)):
            raise ArithmeticError("Nonfinite prediction")
        scores[key] = (actual, b.mask)
        for fold in dict.fromkeys(r["fold"] for r in rows):
            train, held = masks(b, key, fold, name)
            if train.any() or held.any():
                checks[fold].append((key, train, held))
    result = {}
    for fold, entries in checks.items():
        ids = [i for i, f in enumerate(rows) if f["fold"] == fold]
        fits = [rows[i] for i in ids]
        winner = choose(fits)
        best = next(i for i in ids if rows[i] is winner)
        train = np.hstack([scores[k][0][ids, :][:, t] for k, t, _ in entries])
        held = np.hstack([scores[k][0][ids, :][:, h] for k, _, h in entries])
        norms = np.max(abs(train), axis=1)
        eligible = norms <= 1
        for f, errors in zip(fits, train, strict=True):
            truth = rp.summary(errors)
            for k, v in truth.items():
                if abs(v - f["training"][k]) > 1e-7:
                    raise ArithmeticError(f"Failed to reproduce training {k}")

        def on_target(atom):
            val = np.hstack(
                [
                    e[ids, :][:, mask]
                    for k, (e, mask) in scores.items()
                    if k.startswith(atom + "-")
                ]
            )
            return np.sum(abs(val) <= 1, axis=1)

        control = on_target("g2")
        holdout = np.sum(abs(held) <= 1, axis=1)

        def aggregate(counts, total):
            passing = counts[eligible]
            return dict(
                total=total,
                also_pass=int(sum(passing == total)),
                best_count=int(max(passing)) if len(passing) else None,
            )

        def label(r):
            return (
                f'{r["law"]}-{r["family"]}-{r.get("mode","d")}-{len(r["coefficients"])}'
            )

        out = dict(
            trials=len(ids),
            eligible=int(sum(eligible)),
            by_model=Counter(
                label(f) for f, yes in zip(fits, eligible, strict=True) if yes
            ),
            best_training_max=float(min(norms)),
            winner=winner,
            g2=aggregate(control, 147),
            scores={k: rp.summary(e[best, mask]) for k, (e, mask) in scores.items()},
        )
        if held.shape[1]:
            out["withheld"] = aggregate(holdout, held.shape[1])
            out["selected_held"] = {
                k: rp.summary(scores[k][0][best, h]) for k, t, h in entries if h.any()
            }
            out["withheld_row_indices"] = {
                k: np.flatnonzero(h).tolist() for k, t, h in entries if h.any()
            }
        result[fold] = out
    return result


def summarize(root, name):
    path = root / "inputs.json"
    records, files = read(root, name)
    results = audit(path, name, records)
    for fold, r in results.items():
        w = r["winner"]
        details = {}
        if fold in ("all", "expanded"):
            keys = rp.source(path)
        else:
            keys = r["selected_held"]
        for key in keys:
            v = direct(path, key, w)
            if v["primary"]["passes"] != r["scores"][key]["passes"]:
                raise ArithmeticError("Classifications changed on direct replay")
            details[key] = v
        r["direct"] = details
        if fold in ("all", "expanded"):
            refined = {k: direct(path, k, w, 112) for k in rp.source(path)}
            r["full_J_change"] = max(
                max(abs(refined[k]["signed"] - v["signed"])) for k, v in details.items()
            )
            r["full_J_counts"] = {k: v["primary"]["passes"] for k, v in refined.items()}
        print(
            name,
            fold,
            r["eligible"],
            r["best_training_max"],
            w["law"],
            w["family"],
            len(w["coefficients"]),
            r.get("withheld"),
            {k: v["passes"] for k, v in r.get("selected_held", {}).items()},
            r["g2"] if fold == "all" else "",
            flush=True,
        )
    save(
        root / f"{name}-scores.json",
        jsonable(dict(inputs=sha(path), files=files, folds=results)),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("name", choices=PROGRAMS)
    args = parser.parse_args()
    summarize(ROOT, args.name)
