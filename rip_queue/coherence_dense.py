"""Dense reconstruction of the new encounter distributions and reserved controls."""

from simulator.job_budget import enter

if __name__ == "__main__":
    enter(exclusive=True)

import argparse
import json
from pathlib import Path
from types import SimpleNamespace
import numpy as np
from . import coherence_score as cs
from . import transit_predict as p
from .data import save, sha
from .g_return import jsonable

cr = cs.s.cr
tp = cs.tp
fs = tp.fs
fm = tp.fm
fa = p.fa
gp = tp.gp
ds = p.ds


def events(index, order):
    if not 0 <= index < 8:
        raise ValueError("Unknown event")
    if index < 2:
        return [(0.0, 1.0)]
    if index % 2:
        return [(None, 1.0)]
    return list(zip(*cr.nodes(order), strict=True))


def travel(k, e, length, scale, z, order="pair"):
    size = np.clip(np.minimum(k, e), 0.0, scale)

    def wave(fraction):
        u = k - size * fraction
        return np.exp(1j * length * np.sqrt(2 * u + (u / ds.es.C) ** 2))

    if z is not None:
        return wave(z)
    x, w = cr.nodes(order)
    return w @ wave(x[:, None])


def scatter(packets, i, law, rate, scale, offset, sample, order):
    shape = gp.rp.SHAPES[i]
    separate, local, arc, negative, mode, spin = gp.rp.LAWS[law]
    if not separate or mode == 3:
        raise ValueError("Wrong launch")
    length = shape.radius * (np.pi if arc else 1.0) * (1 + offset)
    changes, release = {}, {}
    worst = 0.0
    for j, w in packets.items():
        raw = w["outgoing"] @ ds.es.port(shape, j)
        idx, ell = w["labels"].T
        levels = w["orbitals"]
        e = levels[idx, 2]
        k = float(w["energy"]) / ds.es.HARTREE - (e - levels[0, 2])
        d = travel(k, e, length, scale, sample, order)
        b = w["start"]
        delta = np.zeros_like(b)
        release[j] = np.zeros_like(b.real)
        for s in (0, 1):
            power = abs(raw[s]) ** 2
            total = power.sum()
            if total <= 1e-20 or not rate or not ds.es.SPINS[spin][s]:
                continue
            u = np.sqrt(power / total)
            if mode == 2:
                u *= (-1.0) ** ((levels[idx, 0] + ell - j) / 2)
            v = np.eye(len(k))
            if mode:
                v -= 2 * np.outer(u, u)
            z = (-1) ** negative * d[:, None] * v * d[None, :]
            load = rate / 8 * (power if local else np.full_like(k, total))
            r = 1 / (1 + load)
            t = np.sqrt(load * (2 + load)) * r
            # (I-RZ)l=Tb multiplied on the left by R^-1. Add the
            # small positive load separately when a threshold phase vanishes.
            mat = np.eye(len(k), dtype=complex) - np.diag((-1) ** negative * d * d)
            if mode:
                mat += 2 * (-1) ** negative * np.outer(d * u, d * u)
            mat[np.diag_indices(len(k))] += load
            active = load > 0
            inside = np.zeros_like(d)
            inside[active] = np.linalg.solve(
                mat[np.ix_(active, active)], (t * b[s] / r)[active]
            )
            far = v @ (d * inside)
            if sample is None:
                loss = np.where(e > 0, np.maximum(0.0, 1 - abs(d) ** 2), 0.0)
                release[j][s] = loss * (abs(inside) ** 2 + abs(far) ** 2)
            delta[s] = -r * load * b[s] - t * (z @ inside)
        defect = np.max(abs((abs(b + delta) ** 2 + release[j]).sum(axis=1) - 1))
        if not defect < 1e-8:
            raise ArithmeticError(("Unbalanced direct prediction", j, defect))
        worst = max(worst, defect)
        changes[j] = delta[None]
    return changes, release, worst


def expand(source, weights, order):
    spec = []
    mix = []
    for i, mass in weights:
        index, code = divmod(i, cs.STEP)
        scale = [0.0, *cr.SCALES.values()][index // 2]
        for (k, x), w in p.gt.expand([(code, 1.0)]).items():
            shape, law = divmod(k, 192)
            with np.load(source / f"{shape:03d}.npz", allow_pickle=False) as rec:
                rate = rec["rate"][law]
            for z, q in events(index, order):
                mix.append((len(spec), w * mass * q))
                spec.append((shape, law, rate, scale, x, z, order))
    if abs(sum(v for i, v in mix) - 1) > 1e-10:
        raise ArithmeticError("Incorrect weights")
    return spec, mix


def fresh(folder, n, k, e, spec, mix):
    if k == "base":
        packets = fa.pool.pb.packets(folder, folder, n, e, range(1, 17))
        raw = p.gd.assemble(folder, n, e, packets)
    else:
        packets, raw = p.enlarged(folder, n, k, e)
    original = SimpleNamespace(
        det=tp.st.law.inv.beam(tp.st.law.donors.INPUT, str(n), 16).det
    )
    d = fa.Direct(n, e, packets, original, raw)
    counts = []
    worst = 0.0
    for args in spec:
        delta, release, err = scatter(packets, *args)
        worst = max(worst, err)
        counts.append(d.counts(delta, release))
    return dict(
        result=fa.ra.da.ea.read(fs.km.ROWS, p.probe.combine(counts, mix)),
        defect=worst,
        spread=d.spread,
    )


def study(source, extra, beam, full, score, out, group, mode, edge):
    info = json.loads(score.read_bytes())
    if info["code"] != sha(cs.__file__) or info["inputs"]["code"] != sha(cs.s.__file__):
        raise ValueError("Changed weights")
    ref = info["cases"][group][mode]
    spec, mix = expand(source, ref["weights"], info["inputs"]["order"])
    m = ds.sw.Model(ds.sw.LOCAL)
    runs = {i: {} for i, _ in mix}
    worst = 0.0
    for key in [
        *m.beams,
        *[(n, u) for n in fs.BOTH for h in fm.WIDTHS for u in (-h, h)],
    ]:
        off = isinstance(key, tuple)
        if off:
            n, u = key
            e = round(54.4 + u, 3)
            det = m.beams[f"{n}-54.4"][-1]
            raw = fa.pool.ab.orbital_shape.raw_target(n, e, ds.sw.LOCAL.parent / "beam")
        else:
            n, e, _, det = m.beams[key]
            if det is not None:
                raw = det.run
        packets = fa.pool.pb.packets(
            extra if off else ds.sw.LOCAL, extra, n, e, fa.pool.WIDE
        )
        if det is not None:
            direct = fa.Direct(n, e, packets, det, raw)
        for i, args in enumerate(spec):
            delta, rel, err = scatter(packets, *args)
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
    result = fa.ra.transfer.transfer(
        m.rows, m.data["fletcher"], mix, runs, {"original_counts": []}, []
    )
    b = result["beams"]
    spin = fs.table(np.stack([b[f"{n}-{e}"]["pair"] for n, e in fm.spin.KEYS]))
    values = dict(
        zip(
            [t[:3] for t in fs.spin_labels()],
            tp.errors(spin, fs.spin_labels()),
            strict=True,
        )
    )
    other = {}
    for n in (34, 36):
        for h in fm.WIDTHS:
            left, right = [
                sum(w * runs[i][n, d]["counts"] for i, w in mix) for d in (-h, h)
            ]
            t = fa.ra.da.ea.read(
                fs.km.ROWS, fa.ra.da.ea.fold(left, b[f"{n}-54.4"]["counts"], right)
            )
            result["widths"][f"{n}-{h:g}"] = dict(left=left, right=right, folded=t)
            for i, v in enumerate(t["signed"]):
                values[h, n, i] = v
        for e in (*tp.ENERGIES, 54.3945, 54.394, 54.395):
            paths = [p.gd.expected(beam, n, e, j) for j in range(113)]
            if not all(path.exists() for path in paths):
                continue
            v = other[f"{n}-{e}"] = fresh(beam, n, "base", e, spec, mix)
            v["inputs"] = [sha(path) for path in paths]
            for i, y in enumerate(v["result"]["signed"]):
                values[e, n, i] = y
            print(
                n,
                e,
                v["result"]["priority"]["passes"],
                v["result"]["prediction"][68],
                flush=True,
            )
        for k in ("p1", "p2"):
            paths = [p.full.path(full, n, k, 54.4, j) for j in range(113)]
            if all(path.exists() for path in paths):
                v = other[f"{n}-{k}"] = fresh(full, n, k, 54.4, spec, mix)
                v["inputs"] = [sha(path) for path in paths]
                print(
                    n,
                    k,
                    v["result"]["priority"]["passes"],
                    v["result"]["prediction"][68],
                    flush=True,
                )
    for e, n, i, row in cs.s.cols():
        if (e, n, i) not in values:
            values[e, n, i] = b[f"{n}-{e or 54.4}"]["signed"][i]
    z = np.array([values[t[:3]] for t in cs.s.cols()])
    check = ref["every_signed"]
    if edge:
        from . import coherence_edge as exact

        result_edge = json.loads(edge.read_bytes())
        if (
            result_edge["score"] != sha(score)
            or result_edge["code"] != sha(exact.__file__)
            or group != "pooled"
            or mode != "both"
        ):
            raise ValueError("Wrong boundary reference")
        check = result_edge["tests"][0]["signed"]
    np.testing.assert_allclose(z, check, rtol=0.0, atol=2e-7)
    if max(abs(z[cs.required(mode)[1]])) > 1:
        raise ArithmeticError("Lost measurement")
    save(
        out,
        jsonable(
            dict(
                code=sha(__file__),
                score=sha(score),
                group=group,
                mode=mode,
                specs=spec,
                mix=mix,
                results=result,
                signed=z,
                edge=sha(edge) if edge else None,
                replay=max(abs(z - check)),
                difference_from_scan=max(abs(z - ref["every_signed"])),
                defect=worst,
                fresh=other,
            )
        ),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for k in ("source", "extra", "beam", "full", "score", "out"):
        parser.add_argument(k, type=Path)
    parser.add_argument("--edge", type=Path)
    parser.add_argument("--group", default="pooled")
    parser.add_argument("--mode", default="both")
    study(**vars(parser.parse_args()))
