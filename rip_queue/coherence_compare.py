"""Dense comparison of enlarged libraries with a common detector and reserved controls."""

from simulator.job_budget import enter

if __name__ == "__main__":
    enter(exclusive=True)

import argparse
import json
from pathlib import Path
import numpy as np
from . import coherence_dense as d
from . import coherence_interior as ci
from .data import save, sha
from .g_return import jsonable

lib = d.cs.s.lib
p = d.p
fa = d.fa
fs = d.fs
fm = d.fm
tp = d.tp


def decode(i):
    key, idx = divmod(i, lib.OFFSET)
    if key not in (0, 1) or idx // tp.STRIDE not in lib.ts.FAMILIES:
        raise ValueError("Invalid launch")
    return (*divmod(idx % tp.STRIDE, 192), lib.KEYS[key])


def inside(z, r):
    if not 0 < r <= 1:
        raise ValueError("Invalid interior")
    return None if z is None else z * r


def expand(source, weights):
    spec, mix = [], []
    for i, mass in weights:
        a, b, key = decode(i)
        with np.load(source / f"{a:03d}.npz", allow_pickle=False) as rec:
            rate = rec["rate"][b]
        for (_, x), w in p.gt.expand([(i % lib.OFFSET, 1.0)]).items():
            mix.append((len(spec), w * mass))
            spec.append((a, b, rate, key, x))
    return spec, mix


def scatter(packets, args):
    if len(args) == 5:
        if not args[2]:
            return (
                {j: np.zeros_like(w["start"])[None] for j, w in packets.items()},
                {j: np.zeros_like(w["start"].real) for j, w in packets.items()},
                0.0,
            )
        return p.scatter(packets, *args)
    if isinstance(args[-1], float):
        return renewed(packets, *args)
    return d.scatter(packets, *args)


gp, ds, travel = d.gp, d.ds, d.travel


def renewed(packets, i, law, rate, scale, offset, sample, order):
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
        if sample is not None:
            raise ValueError("Expected new records")
        d = (
            travel(k, e, length, scale, order) + travel(k, e, length, scale, -order)
        ) / 2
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


def replay(extra, beam, full, spec, mix):
    m = d.ds.sw.Model(d.ds.sw.LOCAL)
    runs = {i: {} for i, _ in mix}
    worst = 0.0

    def check(packets, direct, key=None):
        nonlocal worst
        counts = []
        for i, args in enumerate(spec):
            delta, rel, err = scatter(packets, args)
            worst = max(worst, err)
            if direct is None:
                a, b = fa.pair(m, key, packets, delta, rel)
                runs[i][key] = dict(pair=a, sensitivity=dict(packet=dict(pair=b)))
            else:
                y = direct.counts(delta, rel)
                counts.append(y)
                if key is not None:
                    t = runs[i][key] = dict(counts=y, prediction=y[:, 0] / y[:, 1])
                    if key in ("34-54.4", "36-54.4"):
                        n = direct.n
                        t["third"] = dict(
                            prediction=fa.ar.third_shell(n, packets, delta)[
                                "prediction"
                            ]
                            + fa.released_third(n, packets, rel)
                        )
        if counts:
            return p.probe.combine(counts, mix)

    for key, (n, e, _, det) in m.beams.items():
        packets = fa.pool.pb.packets(d.ds.sw.LOCAL, extra, n, e, fa.pool.WIDE)
        check(packets, fa.Direct(n, e, packets, det, det.run) if det else None, key)
    for n in fm.BOTH:
        for h in fm.WIDTHS:
            for delta in (-h, h):
                e = round(54.4 + delta, 3)
                det = m.beams[f"{n}-54.4"][-1]
                raw = fa.pool.ab.orbital_shape.raw_target(
                    n, e, d.ds.sw.LOCAL.parent / "beam"
                )
                packets = fa.pool.pb.packets(extra, extra, n, e, fa.pool.WIDE)
                check(packets, fa.Direct(n, e, packets, det, raw), (n, delta))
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
    for n in fm.BOTH:
        for h in fm.WIDTHS:
            left, right = [
                sum(w * runs[i][n, z]["counts"] for i, w in mix) for z in (-h, h)
            ]
            t = fa.ra.da.ea.read(
                fs.km.ROWS, fa.ra.da.ea.fold(left, b[f"{n}-54.4"]["counts"], right)
            )
            result["widths"][f"{n}-{h:g}"] = dict(folded=t)
            for i, v in enumerate(t["signed"]):
                values[h, n, i] = v
        for kind, e in [("base", e) for e in p.gd.gb.ENERGIES] + [
            ("p1", 54.4),
            ("p2", 54.4),
        ]:
            paths = [
                (
                    p.gd.expected(beam, n, e, j)
                    if kind == "base"
                    else p.full.path(full, n, kind, e, j)
                )
                for j in range(113)
            ]
            if not all(path.exists() for path in paths):
                continue
            if kind == "base":
                packets = fa.pool.pb.packets(beam, beam, n, e, fa.pool.WIDE)
                raw = p.gd.assemble(beam, n, e, packets)
            else:
                packets, raw = p.enlarged(full, n, kind, e)
            det = m.beams[f"{n}-54.4"][-1]
            direct = fa.Direct(n, e, packets, det, raw)
            t = fa.ra.da.ea.read(fs.km.ROWS, check(packets, direct))
            other[f"{n}-{e if kind=='base' else kind}"] = dict(
                result=t, inputs=[sha(path) for path in paths], spread=direct.spread
            )
            for i, v in enumerate(t["signed"]):
                values[e if kind == "base" else kind, n, i] = v
            print(
                n,
                kind,
                e,
                t["priority"]["passes"],
                t["prediction"][68],
                t["prediction"][96],
                flush=True,
            )
    for e, n, i, row in lib.cols():
        if (e, n, i) not in values:
            values[e, n, i] = b[f"{n}-{e or 54.4}"]["signed"][i]
    signed = np.array([values[t[:3]] for t in ci.select("both", True)[0]])
    return dict(results=result, fresh=other, defect=worst, signed=signed)


def study(source, extra, beam, full, score, out, labels):
    ref = json.loads(score.read_bytes())
    info = dict(
        code=sha(__file__),
        dense=sha(d.__file__),
        law=sha(p.__file__),
        score=sha(score),
        cases={},
    )
    for label in labels:
        if ":" in label:
            if ref["code"] != sha(ci.__file__):
                raise ValueError("Wrong interior")
            radius, panel, key = label.split(":")
            t = ref["cases"][radius][panel][key]
            spec, mix = d.expand(source, t["weights"], "pair")
            # For a refreshed leg scale the limiting energies before the phase is computed.
            spec = [
                (
                    i,
                    l,
                    rate,
                    scale,
                    x,
                    inside(z, float(radius)),
                    "pair" if z is not None else float(radius),
                )
                for i, l, rate, scale, x, z, _ in spec
            ]
            want = t["transfer"]
            pick = ci.select(key, panel == "expanded")[1]
        else:
            if ref["inputs"]["transit_library.py"] != sha(lib.__file__):
                raise ValueError("Wrong library")
            t = ref["cases"][label]
            spec, mix = expand(source, t["weights"])
            want = t["every_signed"]
            pick = d.cs.required(label.split("-")[1])[1]
        v = replay(extra, beam, full, spec, mix)
        z = v["signed"]
        np.testing.assert_allclose(z[: len(want)], want, rtol=0.0, atol=2.0e-7)
        if max(abs(z[pick])) > 1:
            raise ArithmeticError("Lost measurement")
        v.update(replay=max(abs(z[: len(want)] - want)), weights=t["weights"], mix=mix)
        info["cases"][label] = v
        print(label, v["replay"], v["defect"], flush=True)
        save(out, jsonable(info))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for k in ("source", "extra", "beam", "full", "score", "out"):
        parser.add_argument(k, type=Path)
    parser.add_argument("labels", nargs="+")
    study(**vars(parser.parse_args()))
