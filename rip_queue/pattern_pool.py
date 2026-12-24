"""Fit statistical mixtures at 54.4 eV and replay their constituent collisions."""

from simulator.job_budget import enter

if __name__ == "__main__":
    enter(exclusive=True)

import argparse
from copy import copy, deepcopy
from pathlib import Path

import numpy as np

from . import approach_beam as ab
from . import pattern_bounds as pb
from . import pattern_mixture as pm
from . import pattern_spin as ps
from . import pattern_sweep as sw
from .data import save, sha
from .g_return import jsonable

WIDE = range(1, 17)
NAMES = ("signed", "positive", "instant", "light", "delayed", "no_store", "slow_links")


def decode(i):
    k, j = divmod(i, len(ps.GRID))
    return ps.SHARED[k], float(ps.GRID[j])


def select(name):
    def accept(law, f):
        return {
            "signed": True,
            "positive": f >= 0,
            "instant": law.slow == 0,
            "light": law.slow == 1,
            "delayed": law.slow > 0,
            "no_store": law.mode != "store",
            "slow_links": law.slow > 0 and law.mode != "store",
        }[name]

    return np.array(
        [
            i
            for i in range(len(ps.SHARED) * len(ps.GRID))
            for k, f in [decode(i)]
            if accept(sw.LAWS[k], f)
        ]
    )


def load(path, module, n, wide):
    with np.load(path, allow_pickle=False) as data:
        if (
            data["source"] != sha(module.__file__)
            or data["n"] != n
            or data["extended"] != wide
        ):
            raise ValueError(f"Wrong calculation {path}")
        np.testing.assert_array_equal(data["ids"], ps.SHARED)
        np.testing.assert_array_equal(data["grid"], ps.GRID)
        a = data["values"]
    tail = (37,) if module is ps else (106, 2)
    if a.shape != (len(ps.SHARED), len(ps.GRID), 2, *tail) or not np.isfinite(a).all():
        raise ValueError("Incomplete table")
    return a.reshape(-1, 2, *tail)


def cube(x, rows):
    widths = np.array([(r["upper"] - r["lower"]) / 2 for r in rows])
    scale = widths * x[64, :, :, 1].sum(axis=0)
    if min(scale) <= 0:
        raise ValueError("Nonpositive baseline")
    return pm.tests(x, rows) / scale[:, None]


def score(rows, y):
    errors = np.array([sw.ar.sign(r, v) for r, v in zip(rows, y, strict=True)])
    mask = np.array([r["priority"] for r in rows])
    return {
        "prediction": y,
        "signed": errors,
        "priority": sw.ar.summary(errors[mask]),
        "missed": np.flatnonzero(mask & (abs(errors) > 1)),
        "all": sw.ar.summary(errors),
    }


def fit(mats, counts, rows, ids, name):
    subset = select(name)
    matrix = np.concatenate(
        [m[:, :, ids].reshape(len(m), 2, -1) for m in mats], axis=-1
    )[subset]
    res = pm.optimize(matrix)
    labels = [
        (n, int(i), side) for n in (34, 36) for i in ids for side in ("lower", "upper")
    ]
    report = {"size": len(subset), "lower": res["value"], "upper": res["upper"]}
    if res["upper"] < 0:
        # Rounded coefficients tested again on the complete grid with positive weights.
        w = np.round(res["dual"], 10)
        if min(w) < 0 or not sum(w) > 0:
            raise ArithmeticError("Invalid dual")
        bounds = [max(matrix[:, s] @ w) for s in (0, 1)]
        if sum(bounds) >= -1e-7:
            raise ArithmeticError("Insufficient separation")
        report.update(
            separator=[(*k, x) for k, x in zip(labels, w, strict=True) if x],
            maxima=bounds,
        )
    elif res["value"] > 0:
        mix = [(int(subset[i]), s, p) for i, s, p in res["mixture"]]
        couple(mix)
        report.update(
            mixture=mix, components=[(*decode(i), s, p) for i, s, p in mix], beams={}
        )
        for n, b in zip((34, 36), counts, strict=True):
            z = sum(b[i, s] * p for i, s, p in mix)
            if min(z[:, 1]) <= 0:
                raise ArithmeticError("Invalid denominator")
            result = score(rows, z[:, 0] / z[:, 1])
            if max(abs(result["signed"][ids])) > 1:
                raise ArithmeticError("Mixture fails direct score")
            report["beams"][str(n)] = result
    else:
        raise ArithmeticError("Indeterminate sign")
    return report


def couple(components):
    # A convenient joint distribution. No detector here interferes the two spins.
    pairs = [[(i, x) for i, j, x in components if j == s] for s in (0, 1)]
    if any(
        s not in (0, 1) or w < 0 or not np.isfinite(w) for i, s, w in components
    ) or any(abs(sum(x for i, x in col) - 1) > 1e-10 for col in pairs):
        raise ValueError("Invalid spin weights")
    result = []
    left, right = map(list, pairs)
    while left and right:
        i, a = left.pop()
        j, b = right.pop()
        result.append((i, j, min(a, b)))
        if a > b:
            left.append((i, a - b))
        if b > a:
            right.append((j, b - a))
    return result


def search(work, rows, kind):
    paths = [work / f"mix-{kind}-{n}.npz" for n in (34, 36)]
    counts = [
        load(p, pm, n, kind == "wide") for p, n in zip(paths, (34, 36), strict=True)
    ]
    mats = [cube(x, rows) for x in counts]
    mask = np.flatnonzero([r["priority"] for r in rows])
    report = {"sources": {p.name: sha(p) for p in paths}, "cases": {}}
    for name in NAMES if kind == "wide" else NAMES[:2]:
        for key, ids in [("full", mask), ("angular", mask[mask < 69])]:
            res = fit(mats, counts, rows, ids, name)
            report["cases"][name + "-" + key] = res
            print(kind, name, key, res["lower"], res["upper"], flush=True)
            if "mixture" in res or name not in NAMES[:2]:
                break
    return report


class Readout:
    """Independent archived amplitudes, integral projectors and count denominators."""

    def __init__(self, n, e, run, packets, det):
        self.run = deepcopy(run)
        self.e = e
        self.d = copy(det)
        self.norm = abs(e - 54.4) < 0.3
        self.proj = (
            [ab.radial_supply.project(run, m, e) for m in (224, 320)]
            if self.norm
            else []
        )
        self.changes = []
        for j, w in packets.items():
            idx = {tuple(pair): i for i, pair in enumerate(w["labels"])}
            for col in self.run["partials"][str(float(e))][str(j)]["columns"]:
                k = idx[w["visible"][col[0]], col[1]]
                values = np.array([complex(*z) for z in col[2:4]])
                np.testing.assert_allclose(
                    w["start"][:, k], values + int(col[0] == 0), atol=1e-8, rtol=0.0
                )
                self.changes.append((col, j, k, values))
        self.spread = 0.0

    def counts(self, delta):
        for col, j, k, values in self.changes:
            for s, z in enumerate(values + delta[j][0, :, k]):
                col[2 + s] = [z.real, z.imag]
        d = self.d
        table = [ab.readout.amplitudes(self.run, self.e, a) for a in d.angles]
        d.speed = np.array([[s for s, _ in row] for row in table])
        amp = np.array([[v for _, v in row] for row in table])
        y = d.detector(amp, np.zeros((*amp.shape, 1), complex))[0]
        norms = abs(amp) ** 2 @ ab.readout.SPIN_WEIGHTS * d.speed
        if self.norm:
            q = [
                ab.radial_supply.counts(self.run, p, self.e)[0]["two_p"]
                for p in self.proj
            ]
            self.spread = max(self.spread, abs(q[0] - q[1]))
            intensity = norms[:, 2] + 2 * norms[:, 3]
            y = np.r_[
                y,
                [intensity[d.angles.index(a)] / q[-1] for a in ab.t.inv.shapes()[0]],
                q[-1],
            ]
        return ab.score.count_pairs(d, norms, y)


def replay(model, extra, key, mix, offset=0, wide=True, decoder=decode):
    """Use one frozen mixture on the actual partial waves at each energy."""
    n, e, packets, det = model.beams[key]
    if offset and e != 54.4:
        raise ValueError("Invalid offset")
    energy = round(e + offset, 3)
    if extra:
        if offset:
            packets = pb.packets(
                extra, extra, n, energy, WIDE if wide else sw.ar.laws.SECTORS
            )
        else:
            packets = pb.packets(
                sw.LOCAL, extra, n, energy, WIDE if wide else sw.ar.laws.SECTORS
            )
    if det:
        run = (
            ab.orbital_shape.raw_target(n, energy, sw.LOCAL.parent / "beam")
            if offset
            else det.run
        )
        direct = Readout(n, energy, run, packets, det.det)
    total = third = 0.0
    defect = 0.0
    cache = {}
    for i, s, _ in mix:
        if i not in cache:
            k, t = decoder(i)
            z, err = sw.changes(packets, sw.kernels(sw.LAWS[k], energy, packets), [t])
            cache[i] = z
            defect = max(defect, err)
    for i, j, weight in couple(mix):
        delta = {
            k: np.stack([cache[index][k][0, s] for s, index in enumerate((i, j))])[None]
            for k in packets
        }
        if det:
            total += weight * direct.counts(delta)
            if e == 54.4 and not offset and n != 12:
                third += weight * np.array(
                    sw.ar.third_shell(n, packets, delta)["prediction"]
                )
        else:
            total += (
                weight
                * sw.ar.fletcher(
                    e, packets, delta, model.ions[key], model.data["fletcher"]
                )["pair"]
            )
    if not det:
        y = sw.ar.f.spin.asymmetry(*total)
        r = model.data["fletcher"].get(f"{e:g}")
        return dict(
            pair=total,
            flux_defect=defect,
            **(sw.ar.f.score(y, r) if r else {"asymmetry": y}),
        )
    if min(total[:, 1]) <= 0:
        raise ArithmeticError("Nonpositive count")
    result = score(model.rows[f"{e:g}"], total[:, 0] / total[:, 1])
    result.update(flux_defect=defect, integral_change=direct.spread)
    if e == 54.4:
        result.update(
            james_signed=(result["prediction"][105] - 2.13) / 0.213, counts=total
        )
        if not offset and n != 12:
            td = sw.ar.third_debit
            errors = [
                td.mixture.signed_error(y, r)
                for y, r in zip(third, td.readings(), strict=True)
            ]
            result["third"] = {
                "prediction": third,
                "signed_bars": errors,
                "passes": sum(abs(x) <= 2 for x in errors),
            }
    if e == 100:
        result["training_passes"] = int(sum(abs(result["signed"][:25]) <= 1))
    return result


def two_row(v):
    """Test a two-inequality contradiction by a convex combination of the two."""

    def bound(t):
        return (t * v[:, :, 0] + (1 - t) * v[:, :, 1]).max(axis=0).sum()

    from scipy.optimize import minimize_scalar

    opt = minimize_scalar(
        bound, bounds=(0, 1), method="bounded", options={"xatol": 1e-10}
    )
    w = round(opt.x, 9)
    upper = bound(w)
    return {"first": w, "upper": upper} if upper < -1e-7 else None


def joint(work, model, pool):
    from . import pattern_transfer as pt

    rows = list(model.rows["54.4"])
    labels = [("54.4", i) for i in range(len(rows))]
    samples = []
    paths = []
    for e, k in pt.SIZES.items():
        labels.extend((str(e), i) for i in range(k))
        rows.extend(model.rows[str(e)][:k])
    for n in (34, 36):
        path = work / f"transfer-{n}.npz"
        paths.append(path)
        with np.load(path, allow_pickle=False) as data:
            if data["source"] != sha(pt.__file__) or data["n"] != n:
                raise ValueError("Wrong transfer archive")
            np.testing.assert_array_equal(data["ids"], ps.SHARED)
            np.testing.assert_array_equal(data["grid"], ps.GRID)
            b = data["values"].reshape(
                len(ps.SHARED) * len(ps.GRID), 2, sum(pt.SIZES.values())
            )
        a = load(work / f"mix-wide-{n}.npz", pm, n, True)
        samples.append(
            np.concatenate(
                [
                    a,
                    np.stack(
                        [b, np.broadcast_to(pm.WEIGHT[:, None], b.shape)], axis=-1
                    ),
                ],
                axis=2,
            )
        )
    mats = [cube(x, rows) for x in samples]
    result = {
        "files": {p.name: sha(p) for p in paths},
        "cases": {},
        "labels": labels,
        "checks": {},
    }
    for name, r in pool["cases"].items():
        if "mixture" not in r or not name.endswith("-full"):
            continue
        scores = {}
        for n, b in zip((34, 36), samples, strict=True):
            z = sum(b[i, s] * p for i, s, p in r["mixture"])
            y = z[:, 0] / z[:, 1]
            np.testing.assert_allclose(
                y[:106], r["beams"][str(n)]["prediction"], atol=2e-10, rtol=0.0
            )
            for e in pt.SIZES:
                ids = [i for i, (tag, _) in enumerate(labels) if tag == str(e)]
                scores[f"{n}-{e}"] = score([rows[i] for i in ids], y[ids])
        result["checks"][name] = scores
    for extra in ("100", "50", "54", "all"):
        ids = np.array(
            [
                i
                for i, (tag, k) in enumerate(labels)
                if (tag in ("54.4", extra) or extra == "all")
                and (tag == "100" or rows[i]["priority"])
            ]
        )
        r = fit(mats, samples, rows, ids, "signed")
        if "separator" in r:
            cuts = r["separator"]
            matrix = np.stack(
                [
                    mats[(n - 34) // 2][:, :, i, int(side == "upper")]
                    for n, i, side, _ in cuts
                ],
                axis=-1,
            )
            use = list(range(len(cuts)))
            for index in sorted(use, key=lambda k: cuts[k][-1]):
                test = [k for k in use if k != index]
                if not test:
                    break
                if pm.optimize(matrix[:, :, test])["upper"] < -1e-6:
                    use = test
            solution = pm.optimize(matrix[:, :, use])
            w = np.round(solution["dual"], 10)
            bounds = [float(max(matrix[:, s][:, use] @ w)) for s in (0, 1)]
            if sum(bounds) >= -1e-7 or min(w) < 0:
                raise ArithmeticError("Separator too close")
            r["reduced"] = {
                "maxima": bounds,
                "terms": [
                    (cuts[k][0], *labels[cuts[k][1]], cuts[k][2], x)
                    for k, x in zip(use, w, strict=True)
                ],
            }
            if len(use) == 2:
                r["two"] = two_row(matrix[:, :, use])
        result["cases"][extra] = r
        print(extra, r["lower"], r["upper"], r.get("reduced"), flush=True)
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("work", type=Path)
    args = parser.parse_args()
    rows = sw.Model(sw.LOCAL).rows["54.4"]
    for kind in ("wide", "basic"):
        save(args.work / f"pool-{kind}.json", jsonable(search(args.work, rows, kind)))
    import json

    save(
        args.work / "joint.json",
        jsonable(
            joint(
                args.work,
                sw.Model(sw.LOCAL),
                json.loads((args.work / "pool-wide.json").read_bytes()),
            )
        ),
    )
