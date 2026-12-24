"""Dense checks of selected mixtures at nominal and unused energies."""

from simulator.job_budget import enter

if __name__ == "__main__":
    enter(exclusive=True)

import json
import numpy as np
from . import finite_transfer as tx, coherence_reserved as cr
from .data import save, sha
from .g_return import jsonable

tj, ft, st = tx.tj, tx.ft, tx.st
tr = tx.fj.tr
fa = tr.fa
ROOT = tx.ROOT


def catalog():
    cat = tr.catalog(tj.tp.tr.specs())
    for kind, width in ft.OPTIONS:
        cat.extend(
            (kind, (float(ft.fs.WIDTHS[width]), int(i), int(j), r))
            for i, j, r, _ in ft.specs(kind, width)
        )
    return cat


def scatter(waves, event):
    kind, args = event
    if len(args) == 4:
        return ft.fs.scatter(waves, kind, *args, order=32)
    return dict(
        old=st.p.scatter,
        packet=st.pr.scatter,
        supply=st.donor.scatter,
        two=ft.fs.ts.scatter,
    )[kind](waves, *args)[:2]


def fresh(m, root):
    for host, n in (("brain-d1", 34), ("brain-d2", 36), ("brain", 0)):
        for i, k, e in cr.schedule(n):
            key = f"{i}-{k}-{e}"
            file = root / host / (key + ".json")
            if e == 54.4 or not file.exists():
                continue
            t = json.loads(file.read_bytes())
            folder = root / "beam"
            if t["detector"] != sha(st.p.__file__) or t["inputs"] != [
                sha(f) for f in cr.q.paths(folder, i, k, e)
            ]:
                raise ValueError("Mismatched off-center waves")
            if k == "base":
                waves = fa.pool.pb.packets(folder, folder, i, e, fa.pool.WIDE)
                raw = st.p.gd.assemble(folder, i, e, waves)
            else:
                waves, raw = st.p.enlarged(folder, i, k, e)
            yield key, fa.Direct(i, e, waves, m.beams[f"{i}-54.4"][-1], raw), sha(file)


def selected(root):
    t = json.loads((root / "transfer.json").read_bytes())["tests"]
    return {
        k: v
        for k, v in t.items()
        if k.startswith("williams/")
        or k in ("merged/point/both", "merged/full/both", "merged/slow/both")
        or k.endswith(("/nominal", "/both"))
    }


def study(root=ROOT):
    m = st.p.ds.sw.Model(st.h.LIVE)
    cat = catalog()
    cases = selected(root)
    checks = {}

    def check(field, r, y):
        np.testing.assert_allclose(r, y, rtol=0.0, atol=2.0e-9)
        checks[field] = max(checks.get(field, 0.0), np.max(abs(r - y)))

    idx = sorted({i for c in cases.values() for i, w in c["mix"]})
    columns = {name: dict() for name in cases}
    for key in [
        *m.beams,
        *[k for k in tj.scan.NAMES if "-p" in k],
        *[(n, v) for n in (34, 36) for h in (0.01, 0.025, 0.05, 0.1) for v in (-h, h)],
    ]:
        if isinstance(key, tuple):
            d = tj.tc.off(m, *key)
            n, e, det, waves = d.n, d.e, d.det, d.packets
            name = key
        elif "-p" in key:
            d = st.detector(m, key)
            n, e, det, waves = d.n, d.e, d.det, d.packets
            name = key
        else:
            n, e, _, det = m.beams[key]
            name = str(n) if e == 54.4 else key
            waves = fa.pool.pb.packets(st.h.LIVE, st.h.EXTRA, n, e, fa.pool.WIDE)
            if det is not None:
                d = fa.Direct(n, e, waves, det, det.run)
        counts, third = {}, {}
        for i in idx:
            z, rel = scatter(waves, cat[i])
            if det is None:
                counts[i] = np.array(fa.pair(m, key, waves, z, rel))
            else:
                counts[i] = d.counts(z, rel)
                if name in ("34", "36"):
                    third[i] = fa.ar.third_shell(n, waves, z)[
                        "prediction"
                    ] + fa.released_third(n, waves, rel)
        for tag, c in cases.items():
            y = sum(w * counts[i] for i, w in c["mix"])
            columns[tag][name] = y
            if name in c["scores"]:
                check("counts", y, c["scores"][name]["counts"])
            if third:
                check(
                    "third",
                    sum(w * third[i] for i, w in c["mix"]),
                    c["scores"][name]["third"]["prediction"],
                )
        print(name, checks, flush=True)
    out = dict(
        code=sha(__file__),
        source=sha(root / "transfer.json"),
        checks=checks,
        reports={},
        tests={},
    )
    for tag, c in cases.items():
        rec = columns[tag]
        spin = np.stack([rec[f"{n}-{e}"] for n, e in tr.fs.fm.spin.KEYS])
        check("spin", tr.fs.table(spin[:, 0]), c["scores"]["spin"]["counts"])
        k = tr.fs.fm.spin.KEYS.index((36, 147))
        spin[k, 0] = spin[k, 1]
        check("spin-alt", tr.fs.table(spin[:, 0]), c["scores"]["spin-alt"]["counts"])
        folds = {}
        for n in (34, 36):
            for h in (0.01, 0.025, 0.05, 0.1):
                y = fa.ra.da.ea.fold(rec[n, -h], rec[str(n)], rec[n, h])
                key = f"{n}-{h:g}"
                if key in tj.FOLDS:
                    check("fold", y, c["scores"][key]["counts"])
                folds[key] = st.h.read(y)
        out["tests"][tag] = dict(
            events=[(i, w, *cat[i]) for i, w in c["mix"]],
            folds=folds,
            fresh={},
            control=st.h.read(rec["12"]),
            counts12={
                k: v
                for k, v in rec.items()
                if isinstance(k, str) and k.startswith("12-")
            },
        )
    save(root / "replay.json", jsonable(out))
    for k, d, digest in fresh(m, root):
        out["reports"][k] = digest
        y = {i: d.counts(*scatter(d.packets, cat[i])) for i in idx}
        for tag, c in cases.items():
            r = st.h.read(sum(w * y[i] for i, w in c["mix"]))
            out["tests"][tag]["fresh"][k] = r
        save(root / "replay.json", jsonable(out))
        print(k, [r["fresh"][k]["merged"] for r in out["tests"].values()], flush=True)


if __name__ == "__main__":
    study()
