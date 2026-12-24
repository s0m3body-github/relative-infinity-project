"""Dense replay of the same encounter probabilities across the full nominal panel."""

from simulator.job_budget import enter

if __name__ == "__main__":
    enter(exclusive=True)

import argparse
import json
from pathlib import Path
import numpy as np
from . import transit_joint as j
from . import transit_predict as p
from .data import save, sha
from .g_return import jsonable

tp = j.tp
fs = tp.fs
fm = tp.fm
fa = p.fa


def decode(weights):
    if min(w for _, w in weights) < 0 or abs(sum(w for _, w in weights) - 1) > 1e-10:
        raise ValueError("Invalid mixture")
    d = {}
    for i, w in weights:
        k, idx = divmod(i, 13 * tp.STRIDE)
        if k not in range(len(p.KEYS)) or idx // tp.STRIDE not in j.r.ts.FAMILIES:
            raise ValueError(i)
        d.setdefault(p.KEYS[k], []).append((idx, w))
    return d


def expand(source, weights):
    spec = []
    mix = []
    for key, t in decode(weights).items():
        mass = sum(w for _, w in t)
        for (i, x), w in p.gt.expand([(ix, w / mass) for ix, w in t]).items():
            shape, law = divmod(i, 192)
            with np.load(source / f"{shape:03d}.npz", allow_pickle=False) as rec:
                rate = rec["rate"][law]
            mix.append((len(spec), w * mass))
            spec.append((shape, law, rate, key, x))
    return dict(specs=spec, mix={"combined": mix})


def choose(cases, pair):
    ref = cases["coherent+cell"] if pair else cases["pooled"]["both"]["nominal"]
    if "weights" not in ref:
        raise ValueError("Missing feasible mixture")
    return ref


def study(source, extra, beam, joint, out, pairs=None):
    info = json.loads(joint.read_bytes())
    if info["code"] != sha(j.__file__):
        raise ValueError("Changed weights")
    table = info
    if pairs:
        from . import transit_pairs

        table = json.loads(pairs.read_bytes())
        if table["code"] != sha(transit_pairs.__file__) or table["joint"] != sha(joint):
            raise ValueError("Changed pair")
    ref = choose(table["cases"], pairs is not None)
    record = expand(source, ref["weights"])
    mix = record["mix"]["combined"]
    m = p.ds.sw.Model(p.ds.sw.LOCAL)
    runs = {i: {} for i, _ in mix}
    worst = 0.0
    for key, (n, e, _, det) in m.beams.items():
        packets = fa.pool.pb.packets(p.ds.sw.LOCAL, extra, n, e, fa.pool.WIDE)
        if det is not None:
            direct = fa.Direct(n, e, packets, det, det.run)
        for i, spec in enumerate(record["specs"]):
            delta, rel, err = p.scatter(packets, *spec)
            worst = max(worst, err)
            if det is None:
                a, b = fa.pair(m, key, packets, delta, rel)
                t = dict(pair=a, sensitivity=dict(packet=dict(pair=b)))
            else:
                y = direct.counts(delta, rel)
                t = dict(counts=y, prediction=y[:, 0] / y[:, 1])
                if e == 54.4 and n != 12:
                    third = fa.ar.third_shell(n, packets, delta)
                    t["third"] = dict(
                        prediction=third["prediction"]
                        + fa.released_third(n, packets, rel)
                    )
            runs[i][key] = t
        print(key, flush=True)
    for n in (34, 36):
        for u in (-0.025, -0.01, 0.01, 0.025):
            e = round(54.4 + u, 3)
            packets = fa.pool.pb.packets(extra, extra, n, e, fa.pool.WIDE)
            raw = fa.pool.ab.orbital_shape.raw_target(
                n, e, p.ds.sw.LOCAL.parent / "beam"
            )
            direct = fa.Direct(n, e, packets, m.beams[f"{n}-54.4"][-1], raw)
            for i, spec in enumerate(record["specs"]):
                delta, rel, err = p.scatter(packets, *spec)
                worst = max(worst, err)
                runs[i][n, u] = dict(counts=direct.counts(delta, rel))
    result = fa.ra.transfer.transfer(
        m.rows, m.data["fletcher"], mix, runs, {"original_counts": []}, []
    )
    b = result["beams"]
    spin_pairs = np.stack([b[f"{n}-{e}"]["pair"] for n, e in fm.spin.KEYS])
    spin = fs.table(spin_pairs)
    spin_error = tp.errors(spin, fs.spin_labels())
    values = dict(zip([t[:3] for t in fs.spin_labels()], spin_error, strict=True))
    for e, n, i, row in j.selection("nominal", "both")[0]:
        if (e, n, i) not in values:
            values[e, n, i] = b[f"{n}-{e or 54.4}"]["signed"][i]
    cols, pick = j.selection("nominal", "both")
    z = np.array([values[t[:3]] for t in cols])
    np.testing.assert_allclose(z, ref["full_signed"], rtol=0.0, atol=2e-7)
    if abs(z).max() > 1:
        raise ArithmeticError("Lost a measured control")
    fresh = {}
    for n in (34, 36):
        for e in (*tp.ENERGIES, j.r.NEW):
            v = p.point(beam, n, "base", e, record)
            a = v["results"]["combined"]
            if e != j.r.NEW:
                want = [
                    ref["every_signed"][i]
                    for i, t in enumerate(info["columns"])
                    if t[:2] == [e, n]
                ]
                np.testing.assert_allclose(
                    np.array(a["signed"])[j.r.ALL], want, rtol=0.0, atol=2e-7
                )
            fresh[f"{n}-{e}"] = v
            print(n, e, a["priority"]["passes"], a["prediction"][68], flush=True)
    save(
        out,
        jsonable(
            dict(
                code=sha(__file__),
                dense=sha(p.__file__),
                joint=sha(joint),
                pairs=sha(pairs) if pairs else None,
                record=record,
                results=result,
                signed=z,
                replay=max(abs(z - ref["full_signed"])),
                defect=worst,
                fresh=fresh,
            )
        ),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for k in ("source", "extra", "beam", "joint", "out"):
        parser.add_argument(k, type=Path)
    parser.add_argument("--pairs", type=Path)
    study(**vars(parser.parse_args()))
