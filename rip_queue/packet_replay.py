"""Dense replay of the relaxed nominal fit on the original instruments."""

from simulator.job_budget import enter

if __name__ == "__main__":
    enter(exclusive=True)

import json
import numpy as np
from . import packet_study as st, packet_joint as joint, packet_threshold as pt
from . import packet_controls as controls
from .data import save, sha
from .g_return import jsonable

h = st.h
fa = st.p.fa


def study(root):
    source = root / "joint.json"
    case = json.loads(source.read_bytes())["tests"]["independent"]
    mix = case["expanded"]
    events = joint.catalog(root)
    m = st.p.ds.sw.Model(h.LIVE)
    tables = pt.library(root)
    for k in controls.KEYS:
        tables[k] = (np.load(root / "controls" / (k + ".npy"), mmap_mode="r"), None)
    runs = {i: {} for i, _ in mix}
    compare = {"counts": 0.0, "third": 0.0, "defect": 0.0}

    def check(field, y, expected):
        np.testing.assert_allclose(y, expected, rtol=0.0, atol=2.0e-9)
        compare[field] = max(compare[field], np.max(abs(y - expected)))

    scores = {}
    for key in [
        *m.beams,
        *[(n, u) for n in (34, 36) for u in (-0.025, -0.01, 0.01, 0.025)],
        *[k for k in tables if "-p" in k],
    ]:
        off = isinstance(key, tuple)
        ext = not off and "-p" in key
        if ext:
            d = st.detector(m, key, root)
            n, e, det, packets = d.n, d.e, d.det, d.packets
        else:
            if off:
                n, u = key
                e = round(54.4 + u, 3)
                det = m.beams[f"{n}-54.4"][-1]
                raw = fa.pool.ab.orbital_shape.raw_target(n, e, h.LIVE.parent / "beam")
            else:
                n, e, _, det = m.beams[key]
                if det is not None:
                    raw = det.run
            packets = fa.pool.pb.packets(
                h.EXTRA if off else h.LIVE, h.EXTRA, n, e, fa.pool.WIDE
            )
            if det is not None:
                d = fa.Direct(n, e, packets, det, raw)
        label = str(n) if e == 54.4 and not ext else key
        parts = {}
        for i, w in mix:
            kind, spec = events[i]
            scatter = {
                "old": st.p.scatter,
                "packet": st.pr.scatter,
                "supply": st.donor.scatter,
            }[kind]
            delta, rel, *err = scatter(packets, *spec)
            if err:
                compare["defect"] = max(compare["defect"], err[0])
            if det is None:
                a, b = fa.pair(m, key, packets, delta, rel)
                t = dict(pair=a, sensitivity=dict(packet=dict(pair=b)))
            else:
                y = d.counts(delta, rel)
                t = dict(counts=y, prediction=y[:, 0] / y[:, 1])
                if label in tables:
                    check("counts", y, tables[label][0][i])
                if e == 54.4 and n != 12 and not ext:
                    third = fa.ar.third_shell(n, packets, delta)[
                        "prediction"
                    ] + fa.released_third(n, packets, rel)
                    t["third"] = dict(prediction=third)
                    check("third", third, tables[label][1][i])
            parts[i] = t
            if not ext:
                runs[i][key] = t
        if e == 54.4:
            scores[label] = h.read(sum(w * parts[i]["counts"] for i, w in mix))
            if n != 12 and scores[label]["merged"] != 64:
                raise ArithmeticError("Nominal mismatch")
        print(key, compare, flush=True)
    results = fa.ra.transfer.transfer(
        m.rows, m.data["fletcher"], mix, runs, {"original_counts": []}, []
    )
    for n in (34, 36):
        y = results["beams"][f"{n}-54.4"]["third"]["prediction"]
        err = [
            h.td.mixture.signed_error(v / case["scale"], r)
            for v, r in zip(y, h.td.readings(), strict=True)
        ]
        if np.max(np.abs(err)) > 2:
            raise ArithmeticError("Third shell mismatch")
        scores[str(n)]["scaled_third_signed_bars"] = err
        for width in (0.01, 0.025):
            x = results["widths"][f"{n}-{width:g}"]
            x["merged"] = h.read(x["folded"]["counts"])
    save(
        root / "replay.json",
        jsonable(
            dict(
                code=sha(__file__),
                source=sha(source),
                scale=case["scale"],
                mix=[(i, w, *events[i]) for i, w in mix],
                compare=compare,
                scores=scores,
                results=results,
            )
        ),
    )


if __name__ == "__main__":
    study(st.ROOT)
