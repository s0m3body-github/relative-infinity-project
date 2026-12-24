"""Reconstruct selected geometry mixtures by dense inversion on every detector."""

from simulator.job_budget import enter

if __name__ == "__main__":
    enter(exclusive=True)

import argparse
import json
from pathlib import Path
import numpy as np
from . import geometry_score as gs
from . import geometry_price as pr
from . import flight_audit as fa
from .data import save, sha
from .g_return import jsonable

g = gs.g
gp = gs.gp
fs = gs.fs
ds = gs.ds
fm = gp.fm
pool = fa.pool


def expand(mix):
    if min(w for i, w in mix) < 0 or abs(sum(w for i, w in mix) - 1) > 1e-10:
        raise ValueError("Invalid mixture")
    d = {}
    for k, w in mix:
        f, idx = divmod(k, g.STRIDE)
        shape = gp.rp.SHAPES[idx // 192]
        x, weight = gp.plan(shape)
        for t, q in zip(x, weight[f], strict=True):
            if q > 0:
                d[idx, t] = d.get((idx, t), 0.0) + w * q
    return d


def original(t):
    if "full_signed" not in t:
        return np.array(t["signed"])
    z = {r[:3]: j for j, r in enumerate(pr.columns())}
    return np.array([t["full_signed"][z[k]] for k in gp.labels()])


def study(source, extra, screen, out, selected=None):
    info = json.loads(screen.read_bytes())
    if info["inputs"]["geometry_paths.py"] != sha(gp.__file__):
        raise ValueError("Old path law")
    cases = (
        selected
        if selected is not None
        else {key: v for key, v in info["cases"].items() if "weights" in v}
    )
    spec = {}
    mix = {}
    for key, v in cases.items():
        mix[key] = []
        for (i, t), w in expand(v["weights"]).items():
            shape, law = divmod(i, 192)
            with np.load(source / f"{shape:03d}.npz", allow_pickle=False) as rec:
                rate = rec["rate"][law]
            ix = spec.setdefault((shape, law, rate, 0.0, t), len(spec))
            mix[key].append((ix, w))
    runs = {i: {} for i in spec.values()}
    m = ds.sw.Model(ds.sw.LOCAL)
    errors = dict(defect=0.0, integral=0.0, third=0.0, signed=0.0)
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
        if det is not None:
            direct = fa.Direct(n, e, packets, det, run)
        for args, i in spec.items():
            delta, release, defect = fa.scatter(packets, *args)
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
                    t["third"] = dict(prediction=third["prediction"])
            runs[i][key] = t
        print(key, flush=True)
    results = {}
    for name, weights in mix.items():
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
        subset = gs.error(gs.extract(a, other))
        errors["signed"] = max(
            errors["signed"], abs(subset - original(cases[name])).max()
        )
        np.testing.assert_allclose(subset, original(cases[name]), rtol=0.0, atol=2e-7)
        if "active" not in cases[name] and abs(subset).max() > 1:
            raise ArithmeticError("Transfer changed the fitted comparison")
        result["report"] = fs.report(a, other, pairs)
        if "full_signed" in cases[name]:
            r = result["report"]
            pred = {t[:3]: v for t, v in zip(fs.labels(), r["other_signed"])}
            pred.update({t[:3]: v for t, v in zip(fs.spin_labels(), r["spin_signed"])})
            for h in (0.0, 0.01, 0.025):
                for n in fs.BOTH:
                    for j, v in enumerate(r["signed"][fs.W.index(h), fs.BOTH.index(n)]):
                        pred[h, n, j] = v
            y = np.array([pred[tuple(k)] for k in info["columns"]])
            diff = abs(y - cases[name]["full_signed"])
            result["full_change"] = max(diff)
            np.testing.assert_allclose(
                y, cases[name]["full_signed"], rtol=0.0, atol=2e-7
            )
            active = cases[name].get("active", slice(None))
            if max(abs(y[active])) > 1.0:
                raise ArithmeticError("Original fit no longer accepted")
        result["subset"] = subset
        results[name] = result
    save(
        out,
        jsonable(
            dict(
                code=sha(__file__),
                screen=sha(screen),
                audit=sha(fa.__file__),
                mix=mix,
                specs=list(spec),
                errors=errors,
                results=results,
            )
        ),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for k in ("source", "extra", "screen", "out"):
        parser.add_argument(k, type=Path)
    study(**vars(parser.parse_args()))
