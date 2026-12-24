"""Dense wave-by-wave check of the short recovery, grouped and flexible fits."""

from simulator.job_budget import enter

if __name__ == "__main__":
    enter(exclusive=True)

import json
import numpy as np
from . import two_joint as tj, two_source as ts, packet_study as st
from .data import save, sha
from .g_return import jsonable

h = st.h
fa = st.p.fa
fs = tj.tc.fs


def catalog(spec):
    return tj.joint.catalog(st.ROOT) + [
        ("two", (int(pair), int(law), float(k))) for pair, law, k, _ in spec
    ]


def replay(root, cases, data, start, source):
    spec = tj.tp.tr.specs(root)
    events = catalog(spec)
    m = st.p.ds.sw.Model(h.LIVE)
    runs = {i: {} for c in cases.values() for i, w in c["mix"]}
    compare = {}

    def check(field, y, expected):
        np.testing.assert_allclose(y, expected, rtol=0.0, atol=2.0e-9)
        compare[field] = max(compare.get(field, 0.0), np.max(abs(y - expected)))

    for key in [
        *m.beams,
        *[(n, u) for n in (34, 36) for u in (-0.025, -0.01, 0.01, 0.025)],
        *[k for k in data if "-p" in k],
    ]:
        if isinstance(key, tuple):
            d = tj.tc.off(m, *key)
            n, e, det, waves = d.n, d.e, d.det, d.packets
            label = key
        elif "-p" in key:
            d = tj.tp.st.detector(m, key)
            n, e, det, waves = d.n, d.e, d.det, d.packets
            label = key
        else:
            n, e, _, det = m.beams[key]
            label = str(n) if e == 54.4 else key
            waves = fa.pool.pb.packets(h.LIVE, h.EXTRA, n, e, fa.pool.WIDE)
            if det is not None:
                d = fa.Direct(n, e, waves, det, det.run)
        for i in runs:
            kind, args = events[i]
            scatter = {
                "old": st.p.scatter,
                "packet": st.pr.scatter,
                "supply": st.donor.scatter,
                "two": ts.scatter,
            }[kind]
            z, rel, *_ = scatter(waves, *args)
            if det is None:
                a, b = fa.pair(m, key, waves, z, rel)
                t = dict(pair=a, sensitivity=dict(packet=dict(pair=b)))
            else:
                y = d.counts(z, rel)
                t = dict(counts=y, prediction=y[:, 0] / y[:, 1])
                if label in data:
                    check("counts", y, data[label][0][i])
                if label in ("34", "36"):
                    third = fa.ar.third_shell(n, waves, z)[
                        "prediction"
                    ] + fa.released_third(n, waves, rel)
                    t["third"] = dict(prediction=third)
                    check("third", third, data[label][1][i])
            runs[i][key] = t
        print(key, compare, flush=True)
    for i, rec in runs.items():
        pairs = np.stack([rec[f"{n}-{e}"]["pair"] for n, e in fs.fm.spin.KEYS])
        check("spin", fs.table(pairs), data["spin"][0][i])
        pairs[fs.fm.spin.KEYS.index((36, 147))] = rec["36-147"]["sensitivity"][
            "packet"
        ]["pair"]
        check("spin-alt", fs.table(pairs), data["spin-alt"][0][i])
        for n in (34, 36):
            for width in (0.01, 0.025):
                y = fa.ra.da.ea.fold(
                    rec[n, -width]["counts"],
                    rec[f"{n}-54.4"]["counts"],
                    rec[n, width]["counts"],
                )
                check("width", y, data[f"{n}-{width:g}"][0][i])
    out = dict(code=sha(__file__), source=source, compare=compare, tests={})
    # The transfer code expects the original beam names plus the two folds only.
    regular = {
        i: {k: v for k, v in rec.items() if isinstance(k, tuple) or "-p" not in k}
        for i, rec in runs.items()
    }
    for name, c in cases.items():
        mix = c["mix"]
        result = fa.ra.transfer.transfer(
            m.rows, m.data["fletcher"], mix, regular, {"original_counts": []}, []
        )
        b = result["beams"]
        scores = {}
        for label in ("12", *tj.scan.NAMES):
            k = label if "-p" in label else label + "-54.4"
            scores[label] = h.read(sum(w * runs[i][k]["counts"] for i, w in mix))
        third = {}
        for n in ("34", "36"):
            y = b[n + "-54.4"]["third"]["prediction"]
            third[n] = [
                h.td.mixture.signed_error(v / c["level"], r)
                for v, r in zip(y, h.td.readings(), strict=True)
            ]
        for t in result["widths"].values():
            t["merged"] = h.read(t["folded"]["counts"])
        scores100 = sum(
            abs(np.asarray(b[n + "-100"]["signed"])[j]) <= 1
            for n in ("34", "36")
            for j, r in enumerate(m.rows["100"])
            if j < 25 or r["priority"]
        )

        def count(energies):
            return sum(
                b[n + "-" + e]["priority"]["passes"]
                for n in ("34", "36")
                for e in energies
            )

        spin = fs.table(np.stack([b[f"{n}-{e}"]["pair"] for n, e in fs.fm.spin.KEYS]))
        errs = st.p.ds.et.signed(
            [r[-1] for r in fs.spin_labels()], spin[:, 0] / spin[:, 1]
        )
        passed = dict(
            nominal=sum(scores[k]["merged"] for k in tj.scan.NAMES),
            third=sum(np.count_nonzero(abs(np.array(y)) <= 2) for y in third.values()),
            high=scores100 + count(("50", "54")),
            low=count(("16.5", "30")),
            spin=np.count_nonzero(abs(errs) <= 1),
        )
        print(name, passed, sum(passed.values()), flush=True)
        if name == "independent" and sum(passed.values()) != 694:
            raise ArithmeticError("Nominal confirmation failed")
        if name == "spin" and sum(passed.values()) - passed["low"] != 610:
            raise ArithmeticError("Grouped confirmation failed")
        out["tests"][name] = dict(
            mix=[(i, w, *events[i]) for i, w in mix],
            scale=c["level"],
            passed=passed,
            scores=scores,
            results=result,
            spin_signed=errs,
            scaled_third_signed=third,
        )
    return out


def study(root=tj.ROOT):
    data, start = tj.inputs(root, [*tj.KEYS, "spin-alt"])
    tests = json.loads((root / "joint.json").read_bytes())["tests"]
    cases = {key: tests[key]["example"] for key in ("spin", "independent")}
    t = json.loads((root / "screen.json").read_bytes())["tests"]["five-six"]
    if t["omit"] != start:
        raise ValueError("Column order")
    cases["five"] = dict(mix=[(start + i, w) for i, w in t["trial"]], level=1.0)
    out = replay(
        root,
        cases,
        data,
        start,
        {f: sha(root / f) for f in ("joint.json", "screen.json")},
    )
    save(root / "replay.json", jsonable(out))


if __name__ == "__main__":
    study()
