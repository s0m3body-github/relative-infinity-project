"""Combine the electron, light, ionization and elastic readouts at the level of counts."""

from simulator.job_budget import enter

if __name__ == "__main__":
    enter(exclusive=True)

import argparse
import json
from pathlib import Path
import numpy as np
from . import resolved_spin as spin
from . import resolved_transfer as rt
from .data import save, sha
from .g_return import jsonable

rs = rt.rs
ds = rs.ds
rp = rs.rp
km = rs.km
FLETCHER = json.loads(ds.sw.RECORD.read_bytes())["interior"]["fletcher"]


def spin_rows(e):
    data = FLETCHER[str(e)]
    for name in ("rev", "combined"):
        y = data[name]
        lo, hi = (
            (data["rev_error"],) * 2
            if name == "rev"
            else (data["combined_minus"], data["combined_plus"])
        )
        yield name, dict(lower=y - 2 * lo, upper=y + 2 * hi, observed=y, priority=True)


def spin_counts(pair):
    spin.asymmetry(pair)
    s, t = pair.T
    return np.column_stack((s - t, s + 3 * t))


def read(nodes, extra, folder, rate):
    inputs = spin.stamp(ds.sw.LOCAL, extra)
    a = np.empty((len(rate), 2, 27))
    pair = np.empty((len(rate), len(spin.KEYS), 2))
    defect = 0.0
    baseline = 0.0
    for i in range(len(rp.SHAPES)):
        name = f"{i:03d}.npz"
        with np.load(folder / name, allow_pickle=False) as rec:
            if (
                str(rec["fit"]) != sha(nodes / name)
                or json.loads(str(rec["inputs"])) != inputs
            ):
                raise ValueError(f"Stale {name}")
            ids = rec["ids"] + i * len(rp.IDS)
            expected = np.flatnonzero(
                rate[i * len(rp.IDS) : (i + 1) * len(rp.IDS)] > 0
            ) + i * len(rp.IDS)
            np.testing.assert_array_equal(ids[rate[ids] != 0], expected)
            if len(ids):
                a[ids] = rec["elastic"]
                pair[ids] = rec["pairs"]
            defect = max(defect, float(rec["defect"]))
            baseline = max(baseline, float(rec["baseline"]))
    j = np.flatnonzero(rate == 0)[0]
    a[rate == 0] = a[j]
    pair[rate == 0] = pair[j]
    if not np.isfinite(a).all() or defect > 1e-8:
        raise ArithmeticError("Invalid elastic calculation")
    spin.asymmetry(pair)
    return dict(inputs=inputs, defect=defect, baseline=baseline), a, pair


def study(nodes, beam, extra, folder, joint, out):
    info, rate, rms, angular, other = rs.load(nodes, beam, extra)
    result, elastic, pair = read(nodes, extra, folder, rate)
    cases = result["cases"] = {}
    result.update(code=sha(__file__), joint=sha(joint), digest=info["digest"])
    use = np.tile(rp.RESOLVED, len(rp.SHAPES))
    zero = int(np.flatnonzero(rate == 0)[0])
    old = rt.controls()
    elast = ds.rows()["100"][25:]
    fits = json.loads(joint.read_bytes())["cases"]
    keys = spin.KEYS[:15] + [(34, "width")]
    bracket = spin.fold(pair[:, [spin.KEYS.index((34, e)) for e in (55.4, 57, 58.6)]])
    allpairs = np.concatenate((pair[:, :15], bracket[:, None]), axis=1)
    result["examples"] = {}

    def detail(name, mix):
        y = rt.pool(angular, mix)
        z = rt.pool(elastic, mix)
        s = rt.pool(allpairs, mix)
        c = rt.pool(other, mix)
        result["examples"][name] = dict(
            weights=mix,
            elastic=z,
            elastic_signed=ds.et.signed(elast, z),
            spin={
                f"{n}-{e}": dict(
                    pair=v,
                    **ds.sw.ar.f.score(
                        spin.asymmetry(v), FLETCHER["57" if e == "width" else str(e)]
                    ),
                )
                for (n, e), v in zip(keys, s, strict=True)
            },
            angular=y,
            other=c,
        )

    for name in ("resolved-control", "resolved-36", "resolved-wide-angles"):
        detail(name, fits[name]["weights"])

    def attempt(
        name,
        sel=use,
        rows=km.ALL,
        widths=1,
        control=(100, 50),
        spin_test=True,
        with_elastic=True,
        small=False,
    ):
        ids = np.union1d(zero, np.flatnonzero((rate > 0) & sel))
        data = []
        labels = []
        for w in range(widths):
            for h, n in enumerate(rs.BOTH):
                for i in rows:
                    data.append(angular[ids, w, h, i])
                    labels.append((rs.ANG[w], n, i, km.ROWS[i]))

        def absolute(v, label):
            data.append(np.column_stack((v, np.ones(len(ids)))))
            labels.append(label)

        for k, r in enumerate(old):
            if rt.keep(r, control):
                absolute(other[ids, k], r)
        if with_elastic:
            for h, n in enumerate(rs.BOTH):
                for j, r in enumerate(elast):
                    if r["priority"]:
                        absolute(elastic[ids, h, j], (100, n, j + 25, r))
        if spin_test:
            for h, (n, e) in enumerate(keys):
                if n == 12 and not small:
                    continue
                q = spin_counts(allpairs[ids, h])
                for kind, row in spin_rows(57 if e == "width" else e):
                    data.append(q)
                    labels.append((e, n, kind, row))
        t = km.decide(np.stack(data, axis=1), labels, ids)
        cases[name] = t
        if "weights" in t:
            detail(name, t["weights"])
        print(name, len(t.get("weights", [])), t.get("maximum"), flush=True)
        save(out, jsonable(result))
        return "weights" in t

    full = (100, 50, 54)
    angles = [96, *rs.BACK, *rs.CORE, 105, 104]
    for prefix, sel in [("resolved", use), ("all", rate >= 0)]:
        attempt(prefix + "-spin", sel, with_elastic=False)
        attempt(prefix + "-elastic", sel, spin_test=False)
        if attempt(prefix + "-both", sel):
            attempt(prefix + "-both-small", sel, small=True)
        attempt(prefix + "-elastic-alone", sel, rows=[], spin_test=False, control=())
        attempt(prefix + "-elastic-100", sel, rows=[], spin_test=False, control=(100,))
        attempt(prefix + "-light-elastic", sel, control=(), spin_test=False)
        attempt(prefix + "-angles-spin", sel, angles, 4, full, with_elastic=False)
        attempt(prefix + "-angles-both", sel, angles, 4, full)
        attempt(prefix + "-angles-100", sel, angles, 1, full)
        attempt(prefix + "-back", sel, rs.BACK, 4, full)
    save(out, jsonable(result))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("nodes", "beam", "extra", "folder", "joint", "out"):
        parser.add_argument(name, type=Path)
    study(**vars(parser.parse_args()))
