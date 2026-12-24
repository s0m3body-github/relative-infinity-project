"""100 eV training and fixed packet transfer, with the original spin and angular detectors."""

from simulator.job_budget import enter

if __name__ == "__main__":
    enter(exclusive=True)

import argparse
import json
from pathlib import Path
import numpy as np
from . import interval_audit as h, packet_return as pr, packet_batch as pc
from .packet_batch import Bank
from . import packet_supply as donor
from .data import sha, save
from .g_return import jsonable

ROOT = Path("build/packet-test")
p = h.p
WEIGHT = p.ds.WEIGHT
NLAW = len(pr.LAWS)


def detector(m, key, root=ROOT):
    if key.endswith(("p1", "p2")):
        n, ext = key.split("-")
        n = int(n)
        path = root / "brain" / f"{key}-54.4.json"
        source = json.loads(path.read_bytes())
        inputs = [sha(f) for f in h.run.q.paths(root / "full", n, ext, 54.4)]
        if (
            len(inputs) != 113
            or inputs != source["inputs"]
            or source["detector"] != sha(p.__file__)
        ):
            raise ValueError("Unverified expansion")
        packets, raw = p.enlarged(root / "full", n, ext, 54.4)
        return p.fa.Direct(n, 54.4, packets, m.beams[f"{n}-54.4"][-1], raw)
    n, e, _, det = m.beams[key]
    waves = p.fa.pool.pb.packets(h.LIVE, h.EXTRA, n, e, p.fa.pool.WIDE)
    return p.fa.Direct(n, e, waves, det, det.run)


class Readout:
    def __init__(self, bank, d):
        self.d = d
        self.keep = np.array(
            sorted({bank.index(j, k) for j, k, h, col in d.modes if k})
        )
        mat = np.zeros((len(self.keep), len(d.base), 3), complex)
        ix = {v: i for i, v in enumerate(self.keep)}
        for j, k, tag, col in d.modes:
            if k:
                mat[ix[bank.index(j, k)], :, tag - 1 : tag - 1 + col.shape[1]] = col
        self.mat = mat.reshape(len(mat), -1)
        self.fixed = abs(d.base[:, 0]) ** 2 @ WEIGHT * d.speed[:, 0]
        self.parts = [
            (ix[bank.index(j, k)], old[-1], weight) for j, k, old, weight in d.parts
        ]

    def amplitudes(self, v):
        return (v @ self.mat).reshape(len(v), 2, -1, 3).transpose(
            0, 2, 3, 1
        ) + self.d.base[:, 1:]

    def excitation(self, v):
        y = (abs(self.amplitudes(v)) ** 2 @ WEIGHT) * self.d.speed[:, 1:]
        return (y[:, :, 0] + y[:, :, 1] + 2 * y[:, :, 2])[:, self.d.det.ix[0][:25]]

    def counts(self, v):
        d = self.d
        amp = self.amplitudes(v)
        s, p0, p1 = np.moveaxis((abs(amp) ** 2 @ WEIGHT) * d.speed[:, 1:], -1, 0)
        coh = (amp[:, :, 2] * amp[:, :, 1].conj() @ WEIGHT) * d.speed[:, 3]
        pop = p0 + 2 * p1
        z = 2 * p0 - pop
        light = 25.72 * pop + 2.808 * z
        const = 3 * (25.72 - 0.936)
        one = np.ones_like(s)
        a = np.stack(
            (
                s + pop,
                s,
                pop,
                s,
                p0,
                coh.real,
                coh.imag,
                9 * z + 3 * pop,
                -2 * const / 6.295 * coh.real,
                14 * const / 18.59 * coh.imag,
                one * self.fixed,
            ),
            axis=2,
        )
        b = np.stack(
            (one, one, one, pop, pop, pop, pop, light, light, light, one), axis=2
        )
        i, j = d.det.ix
        y = np.stack((a[:, i, j], b[:, i, j]), axis=-1)
        if d.normal:
            total = np.full(len(v), d.total[-1])
            for k, old, weight in self.parts:
                total += weight * (
                    (abs(old + v[:, :, k]) ** 2 - abs(old) ** 2) @ WEIGHT
                )
            shapes = np.stack(
                (
                    pop[:, d.shape],
                    np.broadcast_to(total[:, None], (len(v), len(d.shape))),
                ),
                axis=2,
            )
            y = np.concatenate(
                (y, shapes, np.stack((total, np.ones(len(v))), axis=1)[:, None]), axis=1
            )
        if not np.all(np.isfinite(y)) or np.min(y[:, :, 1]) <= 0:
            raise ArithmeticError("Invalid count pair")
        return y


def train(m, root=ROOT, coupled=False):
    d = detector(m, "34-100")
    rows = m.rows["100"][:25]
    if len(rows) != 25 or any(
        r["channel"] != "excitation" or r["bars"] != 2 for r in rows
    ):
        raise ValueError("Changed training protocol")
    grid = p.ds.et.GRID
    path = root / "training"
    path.mkdir(parents=True, exist_ok=True)
    identity = dict(
        rule=sha(pr.__file__),
        batch=sha(pc.__file__),
        kernel=sha(pc.SOURCE),
        training=rows,
        grid=grid.tolist(),
        laws=pr.LAWS.tolist(),
    )
    if coupled:
        identity["supply"] = sha(donor.__file__)
    for first in range(0, len(pr.es.SHAPES), 8):
        out = path / f"{first:03d}.json"
        if out.exists():
            if json.loads(out.read_bytes())["identity"] != identity:
                raise ValueError("Changed training input")
            continue
        ids = range(first, first + 8)
        bank = (donor.Coupled if coupled else Bank)(d.packets, ids)
        read = Readout(bank, d)
        laws = np.tile(np.arange(NLAW), len(ids))
        shapes = np.repeat(np.arange(len(ids)), NLAW)

        def loss(v):
            return ((2 * p.ds.et.signed(rows, read.excitation(v))) ** 2).mean(axis=1)

        scores = np.empty((len(laws), len(grid)))
        for k in range(0, len(grid), 16):
            g = grid[k : k + 16]
            v = bank.change(
                np.repeat(shapes[::3], len(g)),
                np.repeat(laws[::3], len(g)),
                np.tile(g, len(laws) // 3),
                read.keep,
            )
            for s in range(3):
                scores[s::3, k : k + len(g)] = loss(v * pr.SPIN[s, :, None]).reshape(
                    -1, len(g)
                )
        i = scores.argmin(axis=1)
        rate = grid[i]
        best = scores.min(axis=1)
        left, right = grid[np.maximum(i - 1, 0)], grid[np.minimum(i + 1, len(grid) - 1)]
        for _ in range(12):
            a, b = (left + rate) / 2, (right + rate) / 2
            sa, sb = [loss(bank.change(shapes, laws, x, read.keep)) for x in (a, b)]
            l = (sa < best) & (sa <= sb)
            r = (sb < best) & (sb < sa)
            left, right = np.where(l, left, np.where(r, rate, a)), np.where(
                r, right, np.where(l, rate, b)
            )
            rate = np.where(l, a, np.where(r, b, rate))
            best = np.minimum(best, np.minimum(sa, sb))
        np.testing.assert_allclose(
            loss(bank.change(shapes, laws, rate, read.keep)), best, rtol=0, atol=1.0e-10
        )
        save(
            out,
            jsonable(
                dict(identity=identity, first=first, rate=rate, rms=np.sqrt(best))
            ),
        )
        print(first, np.sqrt(best.min()), np.count_nonzero(rate), flush=True)


class Third:
    """Precompute the coherent Born amplitudes and the n=3 magnetic projections."""

    def __init__(self, bank, n):
        mod = h.td.n3
        read = mod.readout
        source = p.fa.ar.third_sweep.packets()[str(n)]
        d = source["direct"]
        proj = p.fa.ar.third_sweep.projections(str(n))[-1]
        blocks = {
            int(j): [
                (a, ell, np.array([complex(*z) for z in pair]), first)
                for a, ell, pair, first in rows
            ]
            for j, rows in source["blocks"].items()
        }
        totals = mod.projected_totals(d, proj, blocks)
        self.rows = []
        self.totals = []
        ki = d["ki"]
        for row in h.td.readings():
            name = row["orbital"]
            (key,) = [
                key
                for key, (l, i) in d["targets"].items()
                if f"{l+i+1}{'spd'[l]}" == name
            ]
            l = d["targets"][key][0]
            k = d["k"][key]
            pieces = []
            for j, terms in blocks.items():
                for (a, ell, b, first), (target, m, r, im) in zip(
                    terms, proj["projected"][str(j)], strict=True
                ):
                    if a != int(key):
                        continue
                    idx = None
                    if j in bank.waves:
                        w = bank.waves[j]
                        (item,) = np.flatnonzero(
                            np.all(w["labels"] == (a, ell), axis=1)
                        )
                        idx = bank.index(j, item)
                        np.testing.assert_allclose(
                            bank.b[:, idx], b, atol=1.0e-8, rtol=0.0
                        )
                    pieces.append((j, ell, b - 1j * first, idx, complex(r, im)))
            live = [v for v in pieces if v[3] is not None]
            ix = np.array([v[3] for v in live])
            if "angle_deg" not in row:
                residual = np.array([b + amp for j, ell, b, idx, amp in live])
                weight = np.array([np.pi * (2 * j + 1) / ki**2 for j, *_ in live])
                self.totals.append((totals[name], ix, residual, weight))
                continue
            angle = np.radians(row["angle_deg"])
            co = np.cos(angle)
            qz = ki - k * co
            q = np.hypot(k * np.sin(angle), qz)
            moment = sum(
                w * read.spherical_bessel(l, q * r)
                for w, r in zip(d["overlaps"][key], d["edge"], strict=True)
            )
            magnetic = []
            for m in range(l + 1):
                base = (
                    -2
                    * 1j**l
                    * np.sqrt(4 * np.pi)
                    * read.sign(m)
                    * read.harmonic(l, m, qz / q)
                    * moment
                    / q**2
                )
                factor = []
                for j, ell, b, idx, _ in pieces:
                    c = (
                        np.sqrt(np.pi * (2 * j + 1))
                        / (1j * np.sqrt(ki * k))
                        * 1j ** (j - ell)
                        * read.cg(l, m, ell, -m, j)
                        * read.harmonic(ell, -m, co)
                    )
                    base = base + c * b
                    if idx is not None:
                        factor.append(c)
                magnetic.append((base, np.array(factor), k / ki * (2 if m else 1)))
            self.rows.append((ix, magnetic))

    def __call__(self, z):
        values = []
        for ix, magnetic in self.rows:
            v = z[:, :, ix]
            values.append(
                sum(
                    (abs(base + v @ factor) ** 2 @ WEIGHT) * w
                    for base, factor, w in magnetic
                )
            )
        for base, ix, old, weight in self.totals:
            amp = z[:, :, ix].transpose(0, 2, 1)
            values.append(
                base + ((abs(amp + old) ** 2 - abs(old) ** 2) @ WEIGHT) @ weight
            )
        if len(values) != 20:
            raise ValueError("Third shell detector incomplete")
        return np.column_stack(values)


def calibrated(root=ROOT, coupled=False):
    choices = []
    digests = {}
    for i in range(0, len(pr.es.SHAPES), 8):
        f = root / "training" / f"{i:03d}.json"
        t = json.loads(f.read_bytes())
        identity = t["identity"]
        if (
            t["first"] != i
            or identity.get("supply") != (sha(donor.__file__) if coupled else None)
            or identity["rule"] != sha(pr.__file__)
            or identity["batch"] != sha(pc.__file__)
            or identity["kernel"] != sha(pc.SOURCE)
            or identity["training"] != p.ds.rows()["100"][:25]
            or identity["laws"] != pr.LAWS.tolist()
            or identity["grid"] != p.ds.et.GRID.tolist()
        ):
            raise ValueError(f"Obsolete calibration {f}")
        digests[f.name] = sha(f)
        choices.extend(
            [
                (i + h // NLAW, h % NLAW, x, r)
                for h, (x, r) in enumerate(zip(t["rate"], t["rms"], strict=True))
            ]
        )
    if len(choices) != len(pr.es.SHAPES) * NLAW:
        raise ValueError("Missing candidate")
    return np.array(choices), digests


def evaluate(d, spec, third=False, coupled=False):
    shapes, law = spec[:, :2].astype(int).T
    ids, ix = np.unique(shapes, return_inverse=True)
    bank = (donor.Coupled if coupled else Bank)(d.packets, ids)
    read = Readout(bank, d)
    td = Third(bank, d.n) if third else None
    counts, thirds = [], []
    worst = 0.0
    elastic = np.array([col[:, 0] for _, k, _, col in d.modes if k == 0])
    for start in range(0, len(spec), 384):
        s = slice(start, start + 384)
        z = bank.change(ix[s], law[s], spec[s, 2])
        for r, (a, b) in enumerate(
            zip(bank.offsets[:-1], bank.offsets[1:], strict=True)
        ):
            col = bank.b[:, a:b]
            diff = (abs(z[:, :, a:b] + col) ** 2 - abs(col) ** 2).sum(axis=2)
            if coupled:
                diff += (
                    abs(bank.initial[:, r] + bank.ground[:, :, r]) ** 2
                    - abs(bank.initial[:, r]) ** 2
                )
            worst = max(worst, np.max(abs(diff)))
        y = read.counts(z[:, :, read.keep])
        if coupled and d.e == 100:
            amp = d.base[:, 0] + (bank.ground @ elastic).transpose(0, 2, 1)
            y[:, 25:, 0] = ((abs(amp) ** 2 @ WEIGHT) * d.speed[:, 0])[
                :, d.det.ix[0][25:]
            ]
        counts.append(y)
        if third:
            thirds.append(td(z))
    if worst > 1.0e-8:
        raise ArithmeticError("Batched flux error")
    return dict(
        counts=np.concatenate(counts),
        third=np.concatenate(thirds) if third else np.empty((len(spec), 0)),
        defect=worst,
        reciprocity=getattr(bank, "reciprocity", 0.0),
    )


def survey(m, root=ROOT, coupled=False):
    all_specs, training = calibrated(root, coupled)
    take = all_specs[:, 2] > 0
    take[np.flatnonzero(~take)[0]] = True
    spec = all_specs[take]
    print("specs", len(spec), "of", len(take), flush=True)
    out = root / "nominal"
    out.mkdir(exist_ok=True, parents=True)
    info = dict(
        calibration=training,
        supply=sha(donor.__file__) if coupled else None,
        total=len(all_specs),
        indices=np.flatnonzero(take),
        code=sha(__file__),
        detector=sha(p.fa.__file__),
        reports={},
    )
    for key in ("34-100", "34-54.4", "36-54.4", "34-p1", "36-p1", "34-p2", "36-p2"):
        d = detector(m, key, root.parent if coupled else root)
        data = evaluate(d, spec, key.endswith("-54.4"), coupled)
        if key == "34-100":
            err = 2 * p.ds.et.signed(m.rows["100"][:25], data["counts"][:, :25, 0])
            rms = np.sqrt((err**2).mean(axis=1))
            np.testing.assert_allclose(rms, spec[:, 3], atol=2.0e-10, rtol=0.0)
        name = key.replace("-54.4", "")
        file = out / (name + ".npz")
        np.savez(file, spec=spec, **data)
        info["reports"][name] = sha(file)
        print(name, data["defect"], flush=True)
    save(out / "manifest.json", jsonable(info))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage", choices=["train", "survey"])
    parser.add_argument("root", type=Path, nargs="?", default=ROOT)
    parser.add_argument("--coupled", action="store_true")
    args = parser.parse_args()
    {"train": train, "survey": survey}[args.stage](
        p.ds.sw.Model(h.LIVE),
        args.root / "coupled" if args.coupled else args.root,
        args.coupled,
    )
