"""Hold the former fitted strengths fixed to separate propagation from calibration."""

from simulator.job_budget import enter

if __name__ == "__main__":
    enter(exclusive=True)

import json
import numpy as np
from . import finite_panel as fp
from .data import save, sha
from .g_return import jsonable

ft = fp.ft
st = ft.st
fs = ft.fs
ROOT = ft.ROOT


def study():
    m = st.p.ds.sw.Model(st.h.LIVE)
    file = fp.tj.ROOT / "confirm.json"
    old = json.loads(file.read_bytes())["tests"]["williams"]
    ids = [52906, 42253, 27032]
    out = dict(code=sha(__file__), original=sha(file), tests={}, changes={})
    batches = {}
    for kind, width in ft.OPTIONS:
        base = [(i, w, *x) for i, w, g, x in old["mix"] if g == kind]
        cols = np.array(base)
        pairs = cols[:, 2:4].astype(int)
        fit = ft.specs(kind, width, False)
        trained = fit[pairs[:, 0] * len(fs.laws(kind)) + pairs[:, 1]]
        np.testing.assert_array_equal(pairs, trained[:, :2])
        specs = np.vstack(
            [np.column_stack([cols[:, 2:], np.zeros(len(base))]), trained]
        )
        batches[kind, width] = cols, specs
        out["changes"][kind + "-" + width] = [
            (int(t[0]), t[1], t[4], r[2], r[3])
            for t, r in zip(cols, trained, strict=True)
        ]
    for n in (34, 36):
        y = {}
        for delta in (0.0, -0.01, 0.01, -0.025, 0.025):
            d = fp.tc.off(m, n, delta) if delta else st.detector(m, f"{n}-54.4")
            for kind, width in batches:
                cols, specs = batches[kind, width]
                t = fp.tp.evaluate(d, specs, factory=fs.bank(kind, fs.WIDTHS[width]))[
                    "counts"
                ]
                if (kind, "point", delta) not in y:
                    v = fp.tp.evaluate(
                        d, specs[: len(cols)], factory=fs.bank(kind, 0.0)
                    )["counts"]
                    y[kind, "point", delta] = v
                y[kind, width, delta] = t
        for h in (0.0, 0.01, 0.025):
            key = str(n) if not h else f"{n}-{h:g}"
            ref = (
                old["scores"][str(n)]
                if not h
                else old["results"]["widths"][key]["merged"]
            )
            original = np.array(ref["counts"])

            def folded(k, w):
                return (y[k, w, -h] + 2 * y[k, w, 0.0] + y[k, w, h]) / 4

            for width in fs.WIDTHS:
                updates = {}
                for kind in ("two", "supply"):
                    cols, _ = batches[kind, width]
                    point = folded(kind, "point")
                    held, recalibrated = np.split(folded(kind, width), 2)
                    for stage, v in (("held", held), ("trained", recalibrated)):
                        z = (v - point) * cols[:, 1, None, None]
                        updates[stage, kind] = z.sum(axis=0)
                        for i, c in enumerate(cols):
                            if int(c[0]) in ids:
                                updates[stage, str(int(c[0]))] = z[i]
                for stage in ("held", "trained"):
                    updates[stage, "both"] = (
                        updates[stage, "two"] + updates[stage, "supply"]
                    )
                for (stage, source), diff in updates.items():
                    tag = "/".join([width, stage, source])
                    t = st.h.read(original + diff)
                    out["tests"].setdefault(tag, {})[key] = t
                    if source == "both":
                        print(
                            key,
                            tag,
                            t["merged"],
                            [round(t["prediction"][i], 6) for i in [0, 15, 96, 99, 68]],
                            flush=True,
                        )
    save(ROOT / "effect.json", jsonable(out))


if __name__ == "__main__":
    study()
