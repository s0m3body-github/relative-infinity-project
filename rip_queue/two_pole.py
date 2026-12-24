"""Separate the incident phase crossing at p = 2 from the target response."""

from simulator.job_budget import enter

if __name__ == "__main__":
    enter(exclusive=True)

import json
import numpy as np
from . import two_joint as tj, two_source as ts, packet_exact as pe
from .data import save, sha
from .g_return import jsonable


def energy():
    return ts.es.HARTREE * 4 / (1 + np.sqrt(1 + 4 / ts.es.C**2))


def crossing(pair, law):
    exc, arc, x, y, _ = ts.LAWS[law]
    r = ts.PAIRS[pair][0].radius
    return (
        bool(arc and (2 * r + x / 2).is_integer()),
        bool(arc and not exc and (2 * r + y / 2).is_integer()),
    )


def fixed(waves):
    # Only the two-source momentum calculation sees this energy field.
    return {j: dict(w, energy=54.4) for j, w in waves.items()}


def study(root=tj.ROOT):
    data, start = tj.inputs(root, [*tj.tc.pc.KEYS, "spin", *tj.FOLDS[2:]])
    m = tj.st.p.ds.sw.Model(tj.st.h.LIVE)
    spec = tj.tp.tr.specs(root)
    out = dict(
        code=sha(__file__),
        source=sha(root / "confirm.json"),
        pole_eV=energy(),
        targets={},
        tests={},
    )
    case = json.loads((root / "confirm.json").read_bytes())["tests"]["williams"]
    chosen = [52906, 42253]
    paths = {
        i: (w, args) for i, w, g, args in case["mix"] if i in chosen and g == "two"
    }
    for i in chosen:
        pair, law, rate = paths[i][1]
        if crossing(pair, law) != (False, True) or ts.LAWS[law][0]:
            raise ArithmeticError("Unexpected crossing")
        np.testing.assert_array_equal(spec[i - start, :3], [pair, law, rate])

    for n in (34, 36):
        for h in (0.01, 0.025):
            label = f"{n}-{h:g}"
            y = np.array(case["results"]["widths"][label]["merged"]["counts"])
            diff = {i: np.zeros_like(y) for i in chosen}
            for offset in (-h, h):
                d = tj.tc.off(m, n, offset)
                for i, (w, args) in paths.items():

                    def counts(packets):
                        z, rel = ts.scatter(packets, *args)
                        return d.counts(z, rel)

                    diff[i] += (counts(fixed(d.packets)) - counts(d.packets)) * w / 4
            out["targets"][label] = rec = {}
            for keep in [[], [chosen[0]], [chosen[1]], chosen]:
                t = tj.st.h.read(y + sum(diff[i] for i in keep))
                rec[str(keep)] = t
                print(
                    label,
                    keep,
                    t["merged"],
                    [round(t["prediction"][i], 7) for i in (0, 15, 96, 99, 68)],
                    flush=True,
                )
    save(root / "pole.json", jsonable(out))
    # Drop every active new column with a cotangent pole at p=2, including
    # those with only the first mode at the incident energy.
    mask = np.array(
        [not rate or not any(crossing(int(i), int(j))) for i, j, rate, rms in spec]
    )
    data = {
        k: tuple(
            (
                v
                if v is None or v.shape[0] != start + len(mask)
                else v[np.r_[np.ones(start, bool), mask]]
            )
            for v in group
        )
        for k, group in data.items()
    }
    out["remaining"] = int(mask.sum())
    labels, a, b = tj.system(data)
    spaces = np.array([k.split("/")[0] for k in labels])
    base = np.char.find(labels, "/105:") < 0
    full = ~np.isin(spaces, tj.FOLDS)
    for name, ix in [("nominal", full), ("plus25", np.ones(len(full), bool))]:
        use = ix & base
        r = tj.pl.solve(labels[use], a[use], b[use], data)
        t = r.get("minimum", r)
        r["exact"] = pe.verify({k: v[:2] for k, v in data.items()}, t["dual"])
        if r["exact"].get("minimum_lower", np.inf) < 1.25:
            trial = tj.scan.game(labels[ix], a[ix] + 1.25 * b[ix, None])
            r["interior_test"] = trial
        out["tests"][name] = r
        save(root / "pole.json", jsonable(out))
        print(
            name,
            mask.sum(),
            r["exact"].get("minimum_lower"),
            r.get("interior_test", {}).get("lower"),
            flush=True,
        )


if __name__ == "__main__":
    study()
