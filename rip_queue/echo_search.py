"""Count-preserving hydrogen detector for a closed path and its dephased control."""

import numpy as np

from . import echo_store as es
from . import pattern_bounds as pb

laws = es.sw.ar.laws
WEIGHTS = np.array(laws.readout.SPIN_WEIGHTS)
SIZES = {100: 25, 50: 28, 54: 14, 54.4: 106}


class Detector:
    def __init__(self, folder, extra, n, e):
        self.e = e
        js = range(1, 17) if extra else laws.SECTORS
        w = self.packets = pb.packets(folder, extra, n, e, js)
        self.beam = b = (
            laws.inv.beam(laws.donors.INPUT, str(n), max(js)) if e == 54.4 else None
        )
        self.d = d = (
            b.det if b else laws.rp.basis(laws.donors.INPUT, f"{n}-{e:g}", max(js))
        )
        self.ix = d.ix[0][: SIZES[e]]
        if not b and any(r["channel"] != "excitation" for r in d.rows[: SIZES[e]]):
            raise ValueError("Wrong count panel")
        cols, names = laws.angular_columns(e, d.angles, d.speed, js)
        self.mapping = {}
        self.integral = {}
        run = laws.rp.source(laws.donors.INPUT)[f"{n}-{e:g}"]["run"]
        for j in js:
            idx = {tuple(pair): k for k, pair in enumerate(w[j]["labels"])}
            self.mapping[j] = []
            self.integral[j] = []
            for a, l, s, t, _ in run["partials"][str(float(e))][str(j)]["columns"]:
                k = idx[w[j]["visible"][a], l]
                np.testing.assert_allclose(
                    w[j]["start"][:, k],
                    np.array([complex(*s), complex(*t)]) + int(a == 0),
                    atol=1e-8,
                    rtol=0.0,
                )
                if not a:
                    continue
                block = (
                    cols[:, 1:, :, names.index((j, a, l, 0))]
                    + cols[:, 1:, :, names.index((j, a, l, 1))]
                )
                self.mapping[j].append((k, block))
                if b and a == 2:
                    ids = [b.det.names.index((j, a, l, spin)) for spin in (0, 1)]
                    self.integral[j].append((k, b.completed[ids], b.sqrtw[ids] ** 2))

    def profile(self, shape):
        return Profile(self, shape)


class Profile:
    def __init__(self, detector, shape):
        self.detector = detector
        self.shape = shape
        self.p = {}
        terms = []
        activity = []
        self.q = np.zeros((len(detector.packets), 2), complex)
        self.deposit = np.empty_like(self.q.real)
        self.flux_defect = 0.0
        for h, (j, w) in enumerate(detector.packets.items()):
            v, g = es.projection(w, shape, j)
            self.p[j] = v
            self.deposit[h] = (abs(v) ** 2).sum(axis=1)
            err = abs((v.conj() * w["start"]).sum(axis=1) - self.deposit[h])
            base = abs((abs(w["start"]) ** 2).sum(axis=1) - 1)
            self.flux_defect = max(self.flux_defect, float(max(base + 4 * err)))
            activity.append(g)
            terms.append(sum(v[:, k] * col for k, col in detector.mapping[j]))
            # |F-1|^2 = -2 Re(F-1) for a lossless port.
            for k, c, weight in detector.integral[j]:
                self.q[h] += 2 * weight * (c.conj() * v[:, k] - abs(v[:, k]) ** 2)
        if not self.flux_defect < 1e-7:
            raise ArithmeticError("Unbalanced outgoing column")
        self.activity = np.array(activity)
        self.u = np.array(terms)
        self.cross = self.u[:, :, 2] * self.u[:, :, 1].conj()
        self.power = abs(self.u) ** 2

    def counts(self, f, erase=False):
        """For independent phase loss in each J, f is the mean exp(i phase)."""
        d = self.detector.d
        b = self.detector.beam
        if not erase and np.max(abs(abs(f) - 1)) > 1e-9:
            raise ValueError("Nonunitary factor")
        if erase and (np.iscomplexobj(f) or np.any((f < 0) | (f > 1))):
            raise ValueError("Invalid prompt amplitude")
        z = f - 1
        a = d.base[:, 1:] + np.einsum("njs,jacs->nacs", z, self.u, optimize=True)
        power = abs(a) ** 2
        if erase:
            var = 1 - f**2
            power += np.einsum("njs,jacs->nacs", var, self.power, optimize=True)
        norm = (power @ WEIGHTS) * d.speed[:, 1:]
        s, p0, p1 = np.moveaxis(norm, 2, 0)
        p = p0 + 2 * p1
        if not b:
            y = (s + p)[:, self.detector.ix]
            return np.stack((y, np.ones_like(y)), axis=-1)
        coherence = a[:, :, 2] * a[:, :, 1].conj()
        if erase:
            coherence += np.einsum("njs,jas->nas", var, self.cross, optimize=True)
        c = (coherence @ WEIGHTS) * d.speed[:, 3]
        q = b.initial["two_p"] + (z * self.q).real.sum(axis=(1, 2))
        v = 2 * p0 - p
        h = 25.72 * p + 2.808 * v
        k = 3 * 25.72 - 0.936 * 3
        one = np.ones_like(s)
        nums = [
            s + p,
            s,
            p,
            s,
            p0,
            c.real,
            c.imag,
            9 * v + 3 * p,
            -2 * k / 6.295 * c.real,
            14 * k / 18.59 * c.imag,
        ]
        dens = [one, one, one, p, p, p, p, h, h, h]

        def select(parts, shapes, total):
            panel = np.stack(parts, axis=2)[:, d.ix[0], d.ix[1]]
            return np.column_stack((panel, shapes, total))

        y = np.stack(
            [
                select(nums, p[:, b.ix], q),
                select(
                    dens, np.broadcast_to(q[:, None], (len(f), len(b.ix))), one[:, 0]
                ),
            ],
            axis=-1,
        )
        if not np.all(np.isfinite(y)) or np.min(y[:, :, 1]) <= 0:
            raise ArithmeticError("Nonpositive count")
        return y
