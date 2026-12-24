"""Recompute the frozen pair directly at and just inside the energy endpoints."""

from simulator.job_budget import enter

if __name__ == "__main__":
    enter(exclusive=True)

import argparse
import json
from pathlib import Path
import numpy as np
from . import coherence_score as cs
from .data import save, sha
from .g_return import jsonable

s = cs.s
cr = s.cr
tp = s.tp
rp = cr.rp
fm = s.fm
RADII = np.array(
    [
        1.0,
        np.nextafter(1.0, 0.0),
        1.0 - 1.0e-12,
        1.0 - 1.0e-8,
        0.9999,
        0.99,
        0.9,
        0.5,
        0.0,
    ]
)


def phases(k, eps, scale, length, radii):
    if np.min(radii) < 0 or not np.max(radii) <= 1:
        raise ValueError("Invalid endpoints")
    offset = (radii[:, None] * np.array([-1.0, 1.0])).reshape(
        (len(radii), 2) + (1,) * np.ndim(k)
    )
    return length * cr.momentum(k - offset * cr.band(eps, k, scale))


def read(d, shape, law, rate, mode, offsets, radii, spin=False):
    p = rp.Profile(d, shape)
    a, _, u = p.inputs(np.array([law]), np.array([rate]))
    a, u = a[0], u[0]
    k = np.zeros_like(a)
    eps = np.zeros_like(a)
    for h, w in enumerate(d.packets.values()):
        levels = w["orbitals"][:, 2]
        e = levels[w["labels"][:, 0]]
        eps[h, :, : len(e)] = e
        k[h, :, : len(e)] = float(w["energy"]) / tp.gp.ds.es.HARTREE - (e - levels[0])
    scale = [0.0, *cr.SCALES.values()][mode // 2]
    base = phases(k, eps, scale, 1.0, radii)
    size = shape.radius * (np.pi if rp.ARC[law] else 1.0)
    worst = 0.0
    total = 0.0
    for off, w in offsets:
        phi = base * (size * (1 + off))
        if mode % 2:
            q, angle = cr.fresh(np.moveaxis(phi, 1, 0), np.array([0.5, 0.5]))
            # Bound exits never release power, including at a rounded unit modulus.
            zero = cr.band(eps, k, scale) == 0
            q = np.where(zero, 1.0, q)
            angle = np.where(zero, phi[:, 0], angle)
            delta, loss = cr.tr.solve(
                p.b, a, angle + rp.NEGATIVE[law] * np.pi / 2, u, q
            )
        else:
            phi = phi.reshape(-1, *a.shape) + rp.NEGATIVE[law] * np.pi / 2
            delta = rp.return_delta(p.b, a, phi, u)
            loss = np.zeros_like(delta.real)
        defect = np.max(abs((abs(p.b + delta) ** 2 + loss).sum(axis=-1) - 1))
        if not defect < 1.0e-8:
            raise ArithmeticError("Unbalanced endpoint")
        worst = max(worst, defect)
        z = cr.tr.detector(d, p, delta, loss, spin)
        total += w * z.reshape(len(radii), -1, *z.shape[1:]).mean(axis=1)
    return total, worst


def study(folder, extra, source, beam, score, out):
    info = json.loads(score.read_bytes())
    if info["code"] != sha(cs.__file__) or info["inputs"] != s.stamp(
        folder, extra, beam, "pair"
    ):
        raise ValueError("Changed inputs")
    t = info["cases"]["pooled"]["both"]
    s.lib.initialize(folder, extra, source, beam)
    worst = 0.0
    total = 0.0
    for count, (key, mass) in enumerate(t["weights"], 1):
        mode, k = divmod(key, cs.STEP)
        family, index = divmod(k, tp.STRIDE)
        i, law = divmod(index, 192)
        shape = rp.SHAPES[i]
        x, w = tp.gp.plan(shape)
        offsets = [(off, v) for off, v in zip(x, w[family], strict=True) if v > 0]
        with np.load(source / f"{i:03d}.npz", allow_pickle=False) as rec:
            rate = rec["rate"][law]

        def get(d, spin=False):
            nonlocal worst
            z, err = read(d, shape, law, rate, mode, offsets, RADII, spin)
            worst = max(worst, err)
            return z

        nom = {k: get(d) for k, d in fm.targets.items()}
        off = {k: get(d) for k, d in fm.offsets.items()}
        test = {k: get(d) for k, d in tp.fresh.items()}
        pairs = np.stack([get(fm.spin.targets[k], True) for k in fm.spin.KEYS], axis=-2)
        v, _, _ = tp.panel(nom, off, test, pairs)
        low = [get(d)[..., pick, :] for d, pick in s.lib.early]
        total += mass * np.concatenate([v, *low], axis=1)
        if count % 10 == 0:
            print(count, flush=True)
    signed = tp.errors(total, s.cols())
    rec = []
    for r, v, y in zip(RADII, signed, total, strict=True):
        scores = {k: sum(abs(v[cs.required(k)[1]]) <= 1) for k in cs.MODES}
        rec.append(
            dict(
                radius=r,
                signed=v,
                prediction=y[:, 0] / y[:, 1],
                scores=scores,
                worst=max(abs(v)),
                change=max(abs(v - signed[0])),
            )
        )
        print(r, scores, rec[-1]["worst"], rec[-1]["change"], flush=True)
    original = np.array(t["every_signed"])
    save(
        out,
        jsonable(
            dict(
                code=sha(__file__),
                score=sha(score),
                defect=worst,
                tests=rec,
                replay=max(abs(signed[0] - original)),
                difference=signed[0] - original,
            )
        ),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for k in ("folder", "extra", "source", "beam", "score", "out"):
        parser.add_argument(k, type=Path)
    study(**vars(parser.parse_args()))
