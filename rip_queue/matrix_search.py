"""Search real, symmetric two-shell collision laws with a separate calibration beam."""

import sys
import numpy as np
from scipy.optimize import least_squares
from scipy.stats import qmc
from quantum.electron_current.collision_light.readout import SPIN_WEIGHTS
from .backward_comparison import intervals
from .exchange_moments import selected
from .interior_intervals import decode
from .parallel_reductions import parents
from .science import evidence, verdict

PARAMS = {
    "quadrupole": 2,
    "third-shell": 4,
    "radial-exchange": 4,
    "exchange-quadrupole": 4,
    "node-plus": 4,
    "node-minus": 4,
    "two-shell-cost": 4,
    "shared-matrix": 6,
    "full-matrix": 14,
}
COUPLING_CONTROLS = {
    "spin-node": 4,
    "spin-exchange": 4,
    "triplet-node": 2,
    "angular-gradient": 2,
    "spin-matrix": 11,
    "angular-matrix": 8,
    "bounded-node": 5,
}
DIMENSIONS = PARAMS | COUPLING_CONTROLS
SHARDS = 8
POWER = 15


def couplings(family, p, j):
    n = 2 if j < 2 else 1
    k = np.zeros((len(p), 2, n, n))
    if family in ("spin-node", "spin-exchange", "bounded-node"):
        parent = "exchange-quadrupole" if family == "spin-exchange" else "node-minus"
        k = couplings(parent, p[:, :4], j)
        if j == 0:
            k[:, 0] = 0
            if family == "bounded-node":
                k[:, 0] = (
                    0.5e-6
                    * np.tanh(p[:, 4, None, None])
                    * np.array([[1.0, -1.0], [-1.0, 1.0]])
                )
        return k
    if family == "triplet-node":
        par = np.zeros((len(p), 4))
        par[:, 1] = p[:, 0]
        par[:, 3] = p[:, 1]
        return couplings("node-minus", par, j)
    if family == "angular-gradient":
        if j == 1:
            k[:] = p[:, :, None, None] * np.array([[0.5, -0.5], [-0.5, 0.5]])
        if j == 2:
            k[:, :, 0, 0] = 3 * p
        return k
    if family in ("spin-matrix", "angular-matrix"):
        par = np.zeros((len(p), 14))
        if family == "spin-matrix":
            par[:, 3:] = p
        else:
            par[:, 6:] = p
        return couplings("full-matrix", par, j)
    if family == "full-matrix":
        if j == 2:
            k[:, :, 0, 0] = p[:, 12:14]
        else:
            a, b, c = np.moveaxis(p[:, 6 * j : 6 * j + 6].reshape(-1, 2, 3), -1, 0)
            k[:, :, 0, 0] = a
            k[:, :, 1, 1] = b
            k[:, :, 0, 1] = k[:, :, 1, 0] = c
    elif family == "shared-matrix":
        if j < 2:
            k[:, :, 0, 0] = p[:, :2]
            k[:, :, 0, 1] = k[:, :, 1, 0] = p[:, 4:6]
        k[:, :, -1, -1] = p[:, 2:4]
    elif family == "two-shell-cost":
        if j < 2:
            k[:, :, 0, 0] = p[:, :2]
        k[:, :, -1, -1] = p[:, 2:4]
    elif family == "radial-exchange":
        if j < 2:
            k[:, :, 0, 1] = k[:, :, 1, 0] = p[:, 2 * j : 2 * j + 2]
    elif j == 2:
        k[:, :, 0, 0] = p[:, -2:]
    elif family == "third-shell":
        k[:, :, 1, 1] = p[:, :2]
    elif family == "exchange-quadrupole":
        k[:, :, 0, 1] = k[:, :, 1, 0] = p[:, :2]
    elif family in ("node-plus", "node-minus"):
        v = np.array([1.0, 1.0 if family == "node-plus" else -1.0])
        k[:] = p[:, :2, None, None] * np.outer(v, v) / 2
    elif family != "quadrupole":
        raise ValueError(family)
    return k


def sources(k, g, x):
    # Solve (I+K G) y=-K b for each real trial K and each spin.
    kg = k @ g + np.eye(g.shape[-1])
    rhs = -(k @ x[None, :, :, None])[..., 0]
    if g.shape[-1] == 1:
        return rhs / kg[..., 0]
    a, b = kg[..., 0, 0], kg[..., 0, 1]
    c, d = kg[..., 1, 0], kg[..., 1, 1]
    det = a * d - b * c
    return np.stack(
        (
            (d * rhs[..., 0] - b * rhs[..., 1]) / det,
            (a * rhs[..., 1] - c * rhs[..., 0]) / det,
        ),
        axis=-1,
    )


class Detector:
    def __init__(self, record, rows):
        self.rows = rows
        self.angles = sorted({r["angle"] for r in rows})
        idx = [record["angles"].index(a) for a in self.angles]
        self.base = decode(record["base"])[idx]
        self.speed = np.array(record["speed"])[idx]
        self.modes = [
            (decode(s["green"]), decode(s["incident"]), decode(s["basis"])[idx])
            for s in record["sectors"]
        ]
        self.indices = np.array([self.angles.index(r["angle"]) for r in rows])
        self.columns = [r["channel"] for r in rows]

    def predict(self, family, p):
        p = np.atleast_2d(p)
        amps = np.broadcast_to(self.base, (len(p), *self.base.shape)).copy()
        for j, (g, x, basis) in enumerate(self.modes):
            k = couplings(family, p, j)
            if np.any(k):
                y = sources(k, g, x)
                amps += np.einsum("acsi,bsi->bacs", basis, y)
        norm = (abs(amps) ** 2 @ SPIN_WEIGHTS) * self.speed
        elastic, s, p0, p1 = np.moveaxis(norm, -1, 0)
        p_total = p0 + 2 * p1
        co = (
            (amps[:, :, 3] * amps[:, :, 2].conj() @ SPIN_WEIGHTS)
            * self.speed[:, 3]
            / p_total
        )
        values = dict(
            elastic=elastic,
            two_s=s,
            two_p=p_total,
            excitation=s + p_total,
            s_over_p=s / p_total,
            lam=p0 / p_total,
            real=co.real,
            imag=co.imag,
        )
        result = np.column_stack(
            [values[k][:, i] for k, i in zip(self.columns, self.indices, strict=True)]
        )
        if not np.all(np.isfinite(result)):
            raise ArithmeticError("Unresolved outgoing intensity")
        return result


def trials(family, shard):
    n = DIMENSIONS[family]
    rng = qmc.Sobol(n + 1, scramble=True, seed=42121 + n)
    size = 2**POWER
    if shard:
        rng.fast_forward(shard * size)
    u = rng.random(size)
    # Two broad scales and a focused window around each sign of a unit-scale pole.
    which = (4 * u[:, -1]).astype(int)
    return (
        np.array([0.15, 2.0, 0.15, 0.15])[which, None]
        * np.tan(np.pi * (u[:, :-1] - 0.5))
        + np.array([0.0, 0.0, 2.0, -2.0])[which, None]
    )


def search(record, family, shard):
    training = record["energy"] == 100.0
    rows = [r for r in record["rows"] if "data" in r]
    if training:
        if record["model"] != "34":
            raise ValueError("Only the primary 100 eV target sets the interaction")
        rows = [r for r in rows if r["panel"] == "helium-normalized excitation"]
        if len(rows) != 25:
            raise ValueError("Expected original twenty-five calibration inputs")
    else:
        if record["energy"] != 54.4:
            raise ValueError("Unexpected search energy")
        ids = selected(rows, *intervals(rows), "controls")
        rows = [rows[i] for i in ids]
        if len(rows) != 6:
            raise ValueError("Expected six Williams rows")
    detector = Detector(record, rows)
    lo, hi = intervals(rows)
    obs = np.array([r["data"]["observed"] for r in rows])

    def residual(p):
        pred = detector.predict(family, p)
        diff = pred - obs
        return diff / np.where(diff >= 0, hi - obs, obs - lo)

    def cost(r):
        return np.mean(r * r, axis=-1) if training else np.max(abs(r), axis=-1)

    w = np.zeros(DIMENSIONS[family])
    best = float(cost(residual(w))[0])
    passed = 0
    for block in np.array_split(trials(family, shard), 2 ** (POWER - 8)):
        r = residual(block)
        c = cost(r)
        passed += int((np.max(abs(r), axis=1) <= 1).sum())
        i = int(c.argmin())
        if c[i] < best:
            best = float(c[i])
            w = block[i].copy()
    before = best

    def objective(p):
        r = residual(p)[0]
        return r if training else np.sign(r) * np.maximum(abs(r) - 1, 0)

    opt = least_squares(objective, w, max_nfev=160, x_scale="jac")
    c = float(cost(residual(opt.x))[0])
    if c < best:
        best = c
        w = opt.x
    return dict(
        model=record["model"],
        energy=record["energy"],
        family=family,
        shard=shard,
        trials=2**POWER,
        sampled_passes=passed,
        score=best,
        grid_best=before,
        strengths=w.tolist(),
        refined_evaluations=opt.nfev,
        rows=rows,
        prediction=detector.predict(family, w)[0].tolist(),
        band_residual=residual(w)[0].tolist(),
    )


if __name__ == "__main__":
    model, e, family, b = sys.argv[1:]
    packets, hashes = parents("hydrogen-matrix-detector")
    ((p, f),) = packets
    d = f["matrix-detector.json"]
    if (model, float(e)) != (d["model"], d["energy"]):
        raise ValueError("Different collision preparation")
    evidence("matrix-search", dict(inputs=hashes, **search(d, family, int(b))))
    verdict("diagnostic")
