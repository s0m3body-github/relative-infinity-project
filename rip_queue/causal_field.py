"""One lossless incident delay per active mode. Coherent angular and late counts."""

import numpy as np
from scipy.linalg import block_diag
from . import causal_port as cp, causal_snapshot as snap

fr, st, ts = snap.fr, snap.st, cp.ts
pr = st.pr


def factor(g):
    """Factor a time Gram as equally weighted detector inputs with unit incident term."""
    mean = g[1:, 0]
    v = g[1:, 1:] - np.outer(mean, mean.conj())
    eig, U = np.linalg.eigh(v)
    if eig.min() < -1.0e-10 * max(1.0, eig.max()) or abs(g[0, 0] - 1.0) > 1.0e-12:
        raise ArithmeticError("Invalid time Gram")
    n = len(g)
    q = np.exp(2j * np.pi / n * np.outer(np.arange(1, n), np.arange(n)))
    z = mean[:, None] + (U * np.sqrt(np.maximum(0, eig))) @ q
    return np.vstack([np.ones(n), z])


def geometry(w, kind, args):
    i, law, rate = args
    if kind == "two":
        exc, arc, x, y, spin = ts.LAWS[law]
        R = ts.PAIRS[i][0].radius
        active = 2 - exc
    elif kind == "supply":
        group, arc, x, mode, spin = pr.LAWS[law]
        R = pr.es.SHAPES[i].radius
        active = 1
    else:
        raise ValueError("Requires a point source")
    L = R * (np.pi if arc else 1.0)
    p = ts.momenta(w)
    phi = (
        L * p[[0, exc]] + [x * np.pi / 2, y * np.pi / 2]
        if kind == "two"
        else [L * p[0] + x * np.pi / 2]
    )
    en = float(w["energy"]) / ts.es.HARTREE
    delay = 2 * L * (1 + en / ts.es.C**2) / p[0] / ts.es.HARTREE
    return L, active, spin, phi, delay


class Event:
    def __init__(self, waves, kind, args):
        self.waves = waves
        i, law, rate = args
        L, self.m, spin, phi, self.delay = geometry(
            next(iter(waves.values())), kind, args
        )
        self.active = np.flatnonzero(pr.SPIN[spin])
        self.ports = {}
        self.dc = {}
        for j, w in waves.items():
            raw = w["outgoing"] @ (
                ts.sources(i, j)
                if kind == "two"
                else pr.es.port(pr.es.SHAPES[i], j)[:, None]
            )
            if kind == "supply":
                p, angle, groups = pr.channels(w, j)
                group, _, sign, mode, _ = pr.LAWS[law]
            self.dc[j] = np.zeros_like(w["start"])[None]
            for s in self.active:
                b = w["start"][s]
                q = cp.port(b, raw[s], phi, rate, self.m)
                if kind == "supply":
                    # Instantaneous excited-state response acts on every emitted column.
                    for a in [q.prompt, q.C[:, 0]]:
                        a[1:] = pr.direct(
                            a[1:],
                            raw[s, 1:, 0],
                            angle,
                            p * L + sign * np.pi / 2,
                            groups[group],
                            mode,
                            rate,
                        )
                self.ports[j, s] = q
                self.dc[j][0, s] = q.stationary() - b

    def pulse(self, width):
        if width <= 0:
            raise ValueError("Positive spectral width required")
        N = cp.LOBE / (width * self.delay)
        meta = dict(
            duration=N,
            delay=self.delay,
            max_storage=0.0,
            remaining=0.0,
            rounds=0,
            defect=0.0,
            stored={},
        )
        z = {
            j: np.zeros((1 + self.m * len(self.waves), *w["start"].shape), complex)
            for j, w in self.waves.items()
        }
        for s in self.active:
            paths = [self.ports[j, s] for j in self.waves]
            A = block_diag(*(q.A for q in paths))
            f = np.concatenate([q.f for q in paths])
            g, info = cp.record(A, f, N)
            mat = factor(g)
            meta["remaining"] = max(meta["remaining"], info["remaining"])
            meta["rounds"] = max(meta["rounds"], info["rounds"])
            # Stored probability for each separately normalized input.
            k = int(N)
            a = N - k
            for r, (j, q) in enumerate(zip(self.waves, paths, strict=True)):
                h = slice(1 + self.m * r, 1 + self.m * (r + 1))
                z[j][:, s] = (q.prompt - q.b) + (q.C @ mat[h]).T
                defect = abs(
                    np.mean(np.sum(abs(q.b + z[j][:, s]) ** 2, axis=1))
                    - np.vdot(q.b, q.b).real
                )
                meta["defect"] = max(meta["defect"], defect)
                M = np.eye(1 + self.m, dtype=complex)
                M[1:, 0], M[1:, 1:] = q.f, q.A
                x = np.linalg.matrix_power(M, k)[1:, 0]
                hold = (
                    (1 - a) * np.linalg.norm(x) ** 2
                    + a * np.linalg.norm(q.A @ x + q.f) ** 2
                ) / N
                meta["max_storage"] = max(meta["max_storage"], hold)
                meta["stored"][f"{j}/{s}"] = hold
            if (
                abs(
                    sum(
                        v
                        for key, v in meta["stored"].items()
                        if key.endswith("/" + str(s))
                    )
                    - info["stored"]
                )
                > 1.0e-10
            ):
                raise ArithmeticError("Inconsistent storage")
        if meta["defect"] > 1.0e-8:
            raise ArithmeticError("Unbalanced pulse")
        return z, meta


class Reader:
    def __init__(self, waves, d, third=False, m=None, key=None):
        self.waves, self.d, self.model, self.key = waves, d, m, key
        self.td = None
        if d is not None:
            bank = ts.Bank(waves, [0])
            self.read = st.Readout(bank, d)
            if third:
                self.td = st.Third(bank, d.n)
            if d.e == 100:
                self.elastic = np.array(
                    [col[:, 0] for _, k, _, col in d.modes if k == 0]
                )

    def counts(self, z):
        d = self.d
        if d is None:
            mean = {j: a.mean(axis=0, keepdims=True) for j, a in z.items()}
            var = {j: (abs(a - mean[j]) ** 2).mean(axis=0) for j, a in z.items()}
            return (
                np.array(fr.fa.pair(self.model, self.key, self.waves, mean, var)),
                None,
            )
        v = np.concatenate([z[j][:, :, 1:] for j in self.waves], axis=2)
        y = self.read.counts(v[:, :, self.read.keep])
        if d.e == 100:
            ground = np.stack([z[j][:, :, 0] for j in self.waves], axis=2)
            amp = d.base[:, 0] + (ground @ self.elastic).transpose(0, 2, 1)
            y[:, 25:, 0] = ((abs(amp) ** 2 @ st.WEIGHT) * d.speed[:, 0])[
                :, d.det.ix[0][25:]
            ]
        return y.mean(axis=0), self.td(v).mean(axis=0) if self.td else None
