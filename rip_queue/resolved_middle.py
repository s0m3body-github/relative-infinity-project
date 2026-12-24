"""Can one fixed event mixture keep the earlier readings while repairing 70 degrees?"""

from simulator.job_budget import enter

if __name__ == "__main__":
    enter(exclusive=True)

import argparse
import json
from pathlib import Path
import numpy as np
from . import resolved_joint as joint
from .data import save, sha
from .g_return import jsonable

rs = joint.rs
PRESERVE = [96, *rs.BACK, *rs.CORE, 105, 104]
SIDE = [5, 26, 27, 63, 99]


def study(nodes, beam, extra, folder, spin, out):
    info, rate, rms, angular, other = rs.load(nodes, beam, extra)
    report = json.loads(spin.read_bytes())
    if report["code"] != sha(joint.__file__) or report["digest"] != info["digest"]:
        raise ValueError("Library changed")
    inputs, elastic, pair = joint.read(nodes, extra, folder, rate)
    if inputs["inputs"] != report["inputs"]:
        raise ValueError("Spin inputs changed")
    y = report["cases"]["resolved-angles-both"]["labels"]
    rows = rs.ds.rows()
    cases = {}
    result = dict(code=sha(__file__), spin=sha(spin), cases=cases)
    zero = np.flatnonzero(rate == 0)[0]
    split = np.tile(rs.rp.RESOLVED, len(rs.rp.SHAPES))
    old = {tuple(t[:3]): i for i, t in enumerate(joint.rt.controls())}

    def test(name, ids, side, widths=4, controls=True, scale=1.0):
        q = []
        labels = []
        for w, n, i in y:
            if w in rs.ANG or not controls:
                continue
            if (w, n, i) in old:
                z = other[ids, old[w, n, i]]
                v = np.column_stack((z, np.ones(len(ids))))
                r = rows[str(w)][i]
            elif w == 100:
                z = elastic[ids, int(n == 36), i - 25]
                v = np.column_stack((z, np.ones(len(ids))))
                r = rows["100"][i]
            else:
                z = (
                    pair[ids, joint.spin.KEYS.index((n, w))]
                    if w != "width"
                    else joint.spin.fold(
                        pair[ids][
                            :,
                            [joint.spin.KEYS.index((34, e)) for e in (55.4, 57, 58.6)],
                        ]
                    )
                )
                v = joint.spin_counts(z)
                r = dict(joint.spin_rows(57 if w == "width" else w))[i]
            q.append(v)
            labels.append((w, n, i, r))
        for k in range(widths):
            for h, n in enumerate(rs.BOTH):
                for i in [*PRESERVE, *side]:
                    r = rs.km.ROWS[i]
                    if i in side and scale != 1:
                        r = {
                            **r,
                            **{
                                kind: r["observed"] + scale * (r[kind] - r["observed"])
                                for kind in ("lower", "upper")
                            },
                        }
                    q.append(angular[ids, k, h, i])
                    labels.append((rs.ANG[k], n, i, r))
        t = rs.km.decide(np.stack(q, axis=1), labels, ids)
        t["scale"] = scale
        cases[name] = t
        if "weights" in t:
            mix = t["weights"]
            a = joint.rt.pool(angular, mix)
            pred = a[..., 0] / a[..., 1]
            err = rs.ds.et.signed(rs.km.ROWS, pred)
            t.update(
                passes=(abs(err[..., rs.km.ALL]) <= 1).sum(axis=-1),
                side=pred[..., SIDE],
                original_errors=err[..., SIDE],
            )
        print(name, len(t.get("weights", [])), t.get("maximum"), flush=True)
        save(out, jsonable(result))
        return "weights" in t

    for name, pick in [("resolved", split), ("all", rate >= 0)]:
        ids = np.union1d(zero, np.flatnonzero((rate > 0) & pick))
        test(name + "-replay", ids, [])
        test(name + "-yield", ids, [99])
        test(name + "-ratio", ids, [63])
        ok = test(name + "-pair", ids, [63, 99])
        test(name + "-full", ids, SIDE)
        test(name + "-light-only", ids, [63, 99], controls=False)
        test(name + "-center", ids, [63, 99], 1)
        test(name + "-narrow", ids, [63, 99], 2)
        test(name + "-medium", ids, [63, 99], 3)
        if not ok:
            lo, hi = 1.0, 8.0
            if test(name + "-large", ids, [63, 99], scale=hi):
                for k in range(10):
                    mid = (lo + hi) / 2
                    if test(f"{name}-scale-{k}", ids, [63, 99], scale=mid):
                        hi = mid
                    else:
                        lo = mid
                result[name + "-bracket"] = [lo, hi]
                save(out, jsonable(result))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("nodes", "beam", "extra", "folder", "spin", "out"):
        parser.add_argument(name, type=Path)
    study(**vars(parser.parse_args()))
