"""Full real-strength freedom in the two interior orbital sectors, separately per spin."""

from itertools import combinations
import sys
import numpy as np
from scipy.optimize import linprog
from quantum.electron_current.collision_light.readout import SPIN_WEIGHTS
from .backward_comparison import intervals
from .interior_intervals import decode
from .parallel_reductions import parents
from .science import evidence, verdict

MODES = ("2s", "2p")
PAIRS = tuple(combinations(range(3), 2))
SCOPES = ("ratios", "100", "backward", "controls", "priority", "measured")


def phases(h, u):
    return (1 + h.conj() * u) / (1 + h * u)


def inverse(h, z):
    return ((1 - z) / (z * h - h.conj())).real


def circle(base, deltas, h):
    if np.min(abs(h.imag)) < 1e-13:
        raise ArithmeticError("Unresolved real-strength circle")
    d = deltas * ((1 + h) / (2j * h.imag))[:, None, :]
    return np.concatenate(((base + d.sum(axis=0))[None], -d), axis=0)


def coordinates(z):
    # z is a batch of (two modes, two spins); use X_ij = z_i z_j* with z_0 = 1.
    v = np.concatenate((np.ones((len(z), 1, 2), complex), z), axis=1)
    parts = [np.ones(len(z))]
    for s in range(2):
        for i, j in PAIRS:
            q = v[:, i, s] * v[:, j, s].conj()
            parts.extend((q.real, q.imag))
    return np.column_stack(parts)


def products(c, i, j):
    values = np.zeros(13, complex)
    for s, w in enumerate(SPIN_WEIGHTS):
        m = np.outer(c[:, i, s], c[:, j, s].conj()) * w
        values[0] += m.trace()
        for k, (a, b) in enumerate(PAIRS):
            start = 1 + 6 * s + 2 * k
            values[start : start + 2] = m[a, b] + m[b, a], 1j * (m[a, b] - m[b, a])
    return values


def angle_forms(val, h):
    c = circle(
        decode(val["base"]), np.array([decode(val["delta"][m]) for m in MODES]), h
    )
    speeds = val["speed"]
    one = np.eye(1, 13)[0]
    density = [products(c, i, i).real * speeds[i] for i in range(4)]
    e, s, p0, p1 = density
    p = p0 + 2 * p1
    coherence = products(c, 3, 2) * speeds[3]
    # Absolute readout allowance conditional on each reconstructed spin amplitude
    # being accurate to epsilon. Include all phases using the triangle inequality.
    maximum = abs(c).sum(axis=0)
    eps = 1e-7
    errors = (2 * maximum * eps + eps**2) @ SPIN_WEIGHTS * np.array(speeds)
    ee, es, e0, e1 = errors
    ep = e0 + 2 * e1
    ec = float(((maximum[3] + maximum[2]) * eps + eps**2) @ SPIN_WEIGHTS) * speeds[3]
    return dict(
        elastic=(e, one, ee, 0),
        two_s=(s, one, es, 0),
        two_p=(p, one, ep, 0),
        excitation=(s + p, one, es + ep, 0),
        s_over_p=(s, p, es, ep),
        lam=(p0, p, e0, ep),
        real=(coherence.real, p, ec, ep),
        imag=(coherence.imag, p, ec, ep),
    )


def tables(d):
    poles = np.array([[complex(*z) for z in d["modes"][m]["poles"]] for m in MODES])
    by_angle = {int(a): angle_forms(v, poles) for a, v in d["amplitudes"].items()}
    zero = coordinates(np.ones((1, 2, 2), complex))[0]
    return poles, by_angle, zero


def measured(d):
    h, tab, x = tables(d)
    rows = [r for r in d["rows"] if "data" in r]
    lo, hi = intervals(rows)
    ns, ds, en, ed = zip(*(tab[r["angle"]][r["channel"]] for r in rows), strict=True)
    return rows, lo, hi, np.array(ns), np.array(ds), np.array(en), np.array(ed), h, x


def selected(rows, lo, hi, scope):
    def keep(r, l, h):
        a, c = r["angle"], r["channel"]
        if scope == "ratios":
            return a in (30, 90) and c == "s_over_p"
        if scope == "100":
            return a == 100 and c in ("excitation", "s_over_p")
        if scope == "backward":
            return (
                (a == 100 and c in ("excitation", "s_over_p"))
                or (a == 140 and c == "s_over_p")
                or (a == 20 and r["panel"] == "2s method 2")
            )
        if scope == "controls":
            return (
                keep_ratio(r)
                or (a == 100 and c in ("excitation", "s_over_p"))
                or (a == 20 and r["panel"] == "2s method 2")
            )
        if scope == "priority":
            return r.get("reference") is not None and l <= r["reference"] <= h
        if scope == "measured":
            return True
        raise ValueError(scope)

    def keep_ratio(r):
        return r["channel"] == "s_over_p" and r["angle"] in (30, 90, 140)

    return np.array(
        [
            i
            for i, (r, l, h) in enumerate(zip(rows, lo, hi, strict=True))
            if keep(r, l, h)
        ],
        int,
    )


def inequalities(data, ids):
    _, lo, hi, n, d, en, ed, _, zero = data
    lo, hi, n, d, en, ed = lo[ids], hi[ids], n[ids], d[ids], en[ids], ed[ids]
    scales = (hi - lo) * (d @ zero) / 2
    if np.min(scales) <= 0:
        raise ValueError("Nonpositive null signal")
    lower = (lo[:, None] * d - n) / scales[:, None]
    upper = (n - hi[:, None] * d) / scales[:, None]
    forms = np.vstack((lower, upper))
    margin = np.r_[(en + abs(lo) * ed) / scales, (en + abs(hi) * ed) / scales]
    return forms[:, 1:], margin - forms[:, 0]


def matrix(x):
    a = np.eye(3, dtype=complex)
    for k, (i, j) in enumerate(PAIRS):
        a[i, j] = x[2 * k] + 1j * x[2 * k + 1]
        a[j, i] = a[i, j].conj()
    return a


def relaxation(a, b):
    # A nonnegative weighted sum of necessary rows is impossible for |x_i|<=1
    # if -y.b exceeds the one-norm of y.A. Store the PSD cuts for replay.
    cuts = []
    for step in range(100):
        r = linprog(
            np.r_[np.zeros(12), 1.0],
            A_ub=np.c_[a, -np.ones(len(b))],
            b_ub=b,
            bounds=[(-1.0, 1.0)] * 12 + [(0.0, None)],
            method="highs",
        )
        if not r.success:
            raise ArithmeticError(r.message)
        x = r.x[:12]
        y = np.maximum(-r.ineqlin.marginals, 0)
        if y.sum() > 0:
            y /= y.sum()
            margin = float(-y @ b - np.linalg.norm(y @ a, ord=1))
            if margin > 1e-7:
                return dict(
                    status="excluded",
                    certificate_margin=margin,
                    weights=y.tolist(),
                    psd_cuts=cuts,
                    iterations=step + 1,
                )
        added = False
        for spin in range(2):
            eig, v = np.linalg.eigh(matrix(x[6 * spin : 6 * spin + 6]))
            if eig[0] >= -1e-8:
                continue
            u = v[:, 0]
            cut = np.zeros(12)
            for k, (i, j) in enumerate(PAIRS):
                z = u[i].conj() * u[j]
                cut[6 * spin + 2 * k : 6 * spin + 2 * k + 2] = [-2 * z.real, 2 * z.imag]
            a = np.vstack((a, cut))
            b = np.r_[b, np.vdot(u, u).real]
            cuts.append(
                {"spin": spin, "vector": np.stack((u.real, u.imag), axis=-1).tolist()}
            )
            added = True
        if not added:
            return dict(
                status="relaxation-feasible" if r.x[-1] < 1e-7 else "unresolved",
                moment_coordinates=x.tolist(),
                iterations=step + 1,
            )
    return dict(status="unresolved", iterations=100)


def detector(model, energy):
    packets, hashes = parents("hydrogen-interior-detector")
    ((p, f),) = packets
    d = f["interior-detector.json"]
    if (p["model"], float(p["energy"]), d["model"], d["energy"]) != (
        model,
        energy,
        model,
        energy,
    ):
        raise ValueError("Wrong incident detector")
    return d, hashes


if __name__ == "__main__":
    model, scope = sys.argv[1:]
    d, hashes = detector(model, 54.4)
    data = measured(d)
    ids = selected(*data[:3], scope)
    if not len(ids):
        raise ValueError("Empty angular condition")
    evidence(
        "exchange-moments",
        dict(
            model=model,
            scope=scope,
            inputs=hashes,
            rows=ids.tolist(),
            **relaxation(*inequalities(data, ids)),
        ),
    )
    verdict("diagnostic")
