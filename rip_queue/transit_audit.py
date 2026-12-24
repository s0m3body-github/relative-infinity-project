"""Reconstruct the original 570 conditions and report failures outside the fit."""

from simulator.job_budget import enter

if __name__ == "__main__":
    enter(exclusive=True)

import argparse
import json
from pathlib import Path
import numpy as np
from . import transit_predict as predict
from . import transit_panel as tp
from .data import save, sha
from .g_return import jsonable

fa = predict.fa
fs = tp.fs
fm = tp.fm
ds = predict.ds
pool = fa.pool


def identities():
    return (
        [(u, n, j) for u in (0.0, 0.01, 0.025) for n in fs.BOTH for j in fs.km.ALL]
        + [t[:3] for t in fs.labels() if fs.control(t)]
        + [t[:3] for t in fs.spin_labels()]
    )


def study(source, extra, score, out):
    info = json.loads(score.read_bytes())
    if info["inputs"]["geometry_paths.py"] != sha(tp.gp.__file__) or info["inputs"][
        "transit_rule.py"
    ] != sha(tp.tr.__file__):
        raise ValueError("Law changed")
    record = predict.fits(source, score)
    spec = record["specs"]
    runs = {i: {} for i in range(len(spec))}
    errors = dict(defect=0.0, integral=0.0, third=0.0, signed=0.0)
    m = ds.sw.Model(ds.sw.LOCAL)
    hashes = {}
    print("components", len(spec), flush=True)
    for key in [
        *m.beams,
        *[(n, u) for n in fs.BOTH for h in fm.WIDTHS for u in (-h, h)],
    ]:
        off = isinstance(key, tuple)
        if off:
            n, u = key
            e = round(54.4 + u, 3)
            det = m.beams[f"{n}-54.4"][-1]
            run = pool.ab.orbital_shape.raw_target(n, e, ds.sw.LOCAL.parent / "beam")
        else:
            n, e, _, det = m.beams[key]
            if det is not None:
                run = det.run
        packets = pool.pb.packets(extra if off else ds.sw.LOCAL, extra, n, e, pool.WIDE)
        for j in packets:
            path = (
                extra if off or j not in fa.ar.laws.SECTORS else ds.sw.LOCAL
            ) / fa.ar.a.name(n, e, j)
            hashes[path.name] = sha(path)
        if det is not None:
            direct = fa.Direct(n, e, packets, det, run)
        for i, args in enumerate(spec):
            delta, release, defect = predict.scatter(packets, *args)
            errors["defect"] = max(errors["defect"], defect)
            if det is None:
                a, b = fa.pair(m, key, packets, delta, release)
                t = dict(pair=a)
                if key == "36-147":
                    t["sensitivity"] = dict(packet=dict(pair=b))
            else:
                q = direct.counts(delta, release)
                t = dict(counts=q, prediction=q[:, 0] / q[:, 1])
                errors["integral"] = max(errors["integral"], direct.spread)
                if e == 54.4 and n != 12:
                    third = fa.ar.third_shell(n, packets, delta)
                    errors["third"] = max(errors["third"], third["spread"])
                    t["third"] = dict(
                        prediction=third["prediction"]
                        + fa.released_third(n, packets, release)
                    )
            runs[i][key] = t
        print(key, flush=True)
    results = {}
    for name, weights in record["mix"].items():
        result = fa.ra.transfer.transfer(
            m.rows, m.data["fletcher"], weights, runs, {"original_counts": []}, []
        )
        b = result["beams"]
        other = np.concatenate([b[f"{n}-{e}"]["prediction"] for n, e in fs.km.OLD])
        pairs = np.stack([b[f"{n}-{e}"]["pair"] for n, e in fm.spin.KEYS])
        angular = []
        for n in fs.BOTH:
            c = b[f"{n}-54.4"]["counts"]
            v = [c]
            for width in fm.WIDTHS:
                left, right = [
                    sum(w * runs[i][n, d]["counts"] for i, w in weights)
                    for d in (-width, width)
                ]
                z = fa.ra.da.ea.fold(left, c, right)
                v.append(z)
                result["widths"][f"{n}-{width:g}"] = dict(
                    left=left, right=right, folded=fa.ra.da.ea.read(m.rows["54.4"], z)
                )
            angular.append(np.stack(v))
        a = np.stack(angular, axis=1)
        r = result["report"] = fs.report(a, other, pairs)
        pred = {t[:3]: v for t, v in zip(fs.labels(), r["other_signed"], strict=True)}
        pred.update(
            {t[:3]: v for t, v in zip(fs.spin_labels(), r["spin_signed"], strict=True)}
        )
        for h in (0.0, 0.01, 0.025):
            for n in fs.BOTH:
                for j, v in enumerate(r["signed"][fs.W.index(h), fs.BOTH.index(n)]):
                    pred[h, n, j] = v
        y = np.array([pred[tuple(k)] for k in info["columns"][:570]])
        ref = info["cases"][name]["both"]["full_signed"][:570]
        np.testing.assert_allclose(y, ref, rtol=0.0, atol=2e-7)
        if abs(y).max() > 1:
            raise ArithmeticError("Lost fitted measurement")
        errors["signed"] = max(errors["signed"], abs(y - ref).max())
        results[name] = result
        print(name, r["priority"], r["controls"], r["spin_passes"], errors, flush=True)
    save(
        out,
        jsonable(
            dict(
                code=sha(__file__),
                score=sha(score),
                record=record,
                inputs=hashes,
                errors=errors,
                results=results,
            )
        ),
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for k in ("source", "extra", "score", "out"):
        p.add_argument(k, type=Path)
    study(**vars(p.parse_args()))
