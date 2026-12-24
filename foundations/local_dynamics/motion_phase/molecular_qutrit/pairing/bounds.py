"""Linear bounds for all joint frequency masses with fixed Gaussian marginals."""

import argparse
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import json
from statistics import mean
import numpy as np
from scipy import sparse
from scipy.optimize import linprog
from scipy.special import ndtr, ndtri
from .. import records, uncertainty
from ..broadening.study import PREPARATIONS, write
from .response import MODES, SCHEDULES


def observations():
    rows = records.calibrated()
    means = []
    widths = []

    def add(s, route, keys):
        z = rows[records.folder(s, route)]
        err = uncertainty.echo_errors(z)
        for k in keys:
            means.append(float(mean(z[k])))
            widths.append(float(err[k]))

    from ..broadening.controls import ANALYZERS

    for s in records.STATES[:3]:
        add(s, "plain", ANALYZERS)
    for r, k in (("A", "1122"), ("B", "0011")):
        for s in records.STATES:
            add(s, r, [k])
    return np.array(means), np.array(widths)


def covariance(n):
    edges = ndtri(np.linspace(ndtr(-7.0), ndtr(7.0), n + 1))
    edges[[0, -1]] = [-7, 7]
    phi = np.exp(-edges * edges / 2) / np.sqrt(2 * np.pi)
    means = (phi[:-1] - phi[1:]) * n / (ndtr(7.0) - ndtr(-7.0))
    var = 1 - 14 * phi[0] / (ndtr(7.0) - ndtr(-7.0))
    return np.outer(means, means).ravel() / var


class Pairings:
    def __init__(self, n, target, corr=None):
        self.n = n
        self.response = target.reshape(34, n * n)
        self.y, self.band = observations()
        self.c = self.response[:24]
        self.eq = sparse.vstack(
            (
                sparse.kron(sparse.eye(n), np.ones((1, n))),
                sparse.kron(np.ones((1, n)), sparse.eye(n)).tocsr()[:-1],
            ),
            format="csr",
        )
        self.rhs = np.full(2 * n - 1, 1 / n)
        if corr is not None:
            self.eq = sparse.vstack([self.eq, covariance(n)], format="csr")
            self.rhs = np.r_[self.rhs, corr]
        self.ub = np.r_[self.c, -self.c]
        self.limit = np.r_[self.y[:24] + self.band[:24], -self.y[:24] + self.band[:24]]

    def solve(self, f, ub, limit, extra=False):
        eq = (
            sparse.hstack([self.eq, np.zeros((len(self.rhs), 1))], format="csr")
            if extra
            else self.eq
        )
        res = linprog(
            f,
            A_eq=eq,
            b_eq=self.rhs,
            A_ub=ub,
            b_ub=limit,
            method="highs-ds",
            options={
                "primal_feasibility_tolerance": 1e-8,
                "dual_feasibility_tolerance": 1e-8,
            },
        )
        if res.status not in (0, 2):
            res = linprog(
                f,
                A_eq=eq,
                b_eq=self.rhs,
                A_ub=ub,
                b_ub=limit,
                method="highs-ipm",
                options={
                    "presolve": False,
                    "primal_feasibility_tolerance": 1e-8,
                    "dual_feasibility_tolerance": 1e-8,
                },
            )
        if res.status == 2:
            return None
        if not res.success:
            raise RuntimeError(res.message)
        err = max(max(abs(eq @ res.x - self.rhs)), max(ub @ res.x - limit), -min(res.x))
        if err > 3e-7:
            raise ArithmeticError(f"Constraint residual {err}")
        dual = self.rhs @ res.eqlin.marginals + limit @ res.ineqlin.marginals
        if abs(dual - res.fun) > 2e-6:
            raise ArithmeticError("Dual/primal disagreement")
        return res

    def minimum_band(self, controls):
        if controls:
            z, y, b = self.c, self.y[:24], self.band[:24]
            mat = np.c_[np.r_[z, -z], -np.r_[b, b]]
            rhs = np.r_[y, -y]
        else:
            z, y, b = self.response[24:], self.y[24:], self.band[24:]
            mat = np.r_[
                np.c_[self.ub, np.zeros(len(self.limit))],
                np.c_[np.r_[z, -z], -np.r_[b, b]],
            ]
            rhs = np.r_[self.limit, y, -y]
        f = np.r_[np.zeros(self.n**2), 1]
        return self.solve(f, mat, rhs, extra=True)

    def support(self, v):
        return self.solve(-v, self.ub, self.limit)


def coarsen(data, n):
    k = data.shape[-1] // n
    if n * k != data.shape[-1]:
        raise ValueError("Grids must nest")
    return data.reshape(34, n, k, n, k).mean(axis=(2, 4))


def record_witness(lp, mass, background=0.0):
    shape = lp.n
    witness = mass.reshape(shape, shape) - background / shape**2
    i, j = np.nonzero(witness > 1e-12)
    return dict(
        n=shape,
        background=background,
        entries=[[int(a), int(b), float(witness[a, b])] for a, b in zip(i, j)],
        readings=(lp.response @ mass).tolist(),
        correlation=float(covariance(shape) @ mass),
    )


def evaluate(job):
    path, n, mode, prep, corr, detailed, save = job
    data = np.load(path)["response"][MODES.index(mode), PREPARATIONS.index(prep)]
    lp = Pairings(n, coarsen(data, n), corr)
    key = dict(
        bins=n,
        mode=mode,
        prep=prep,
        schedule=path.stem,
        correlation="free" if corr is None else corr,
    )
    row = dict(**key, control_factor="", target_factor="", min_gap="", max_gap="")
    points = []
    witnesses = {}
    ctrl = lp.minimum_band(True)
    if ctrl is None:
        return row, points, witnesses
    row["control_factor"] = ctrl.fun
    if ctrl.fun > 1 + 1e-8:
        return row, points, witnesses
    joint = lp.minimum_band(False)
    row["target_factor"] = joint.fun
    if save:
        witnesses["joint_after_reserving_targets"] = record_witness(lp, joint.x[:-1])
    for s, k in enumerate(records.STATES):
        if not detailed and s != 4:
            continue
        pair = lp.response[[24 + s, 29 + s]]
        directions = [(1, -1), (-1, 1)]
        if detailed:
            directions.extend(((1, 0), (0, 1), (-1, 0), (0, -1), (1, 1), (-1, -1)))
            if s == 4:
                directions.extend(
                    (
                        (2, 1),
                        (1, 2),
                        (-2, 1),
                        (-1, 2),
                        (2, -1),
                        (1, -2),
                        (-2, -1),
                        (-1, -2),
                    )
                )
        for da, db in directions:
            res = lp.support(da * pair[0] + db * pair[1])
            a, b = pair @ res.x
            points.append(
                dict(
                    **key,
                    state=k,
                    weight_A=da,
                    weight_B=db,
                    support=-res.fun,
                    A=a,
                    B=b,
                    gap=a - b,
                )
            )
            if s == 4 and da * db == -1:
                sense = "max_gap" if da > 0 else "min_gap"
                row[sense] = a - b
                if save:
                    witnesses[sense] = record_witness(lp, res.x)
    return row, points, witnesses


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--grid", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--bins", type=int, nargs="+", default=[8, 16, 32])
    p.add_argument("--corr", type=float, nargs="+")
    p.add_argument("--workers", type=int, default=4)
    p.add_argument("--schedule", nargs="+", default=[s[0] for s in SCHEDULES])
    p.add_argument("--modes", nargs="+", default=MODES)
    p.add_argument("--summary-only", action="store_true")
    args = p.parse_args()
    args.out.mkdir(exist_ok=True, parents=True)
    jobs = [
        (
            args.grid / (s + ".npz"),
            n,
            m,
            p,
            r,
            n == max(args.bins) and not args.summary_only,
            n == max(args.bins) and s == "center-0.54" and m == "window",
        )
        for n in args.bins
        for s in args.schedule
        for m in args.modes
        for p in PREPARATIONS
        for r in (args.corr or [None])
    ]
    rows = []
    projs = []
    witnesses = []
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        for summary, points, weights in pool.map(evaluate, jobs):
            rows.append(summary)
            projs.extend(points)
            if weights:
                witnesses.append(dict(settings=summary, witnesses=weights))
    write(args.out / "bounds.csv", rows)
    if projs:
        write(args.out / "projections.csv", projs)
    (args.out / "witnesses.json").write_text(json.dumps(witnesses, indent=2) + "\n")


if __name__ == "__main__":
    main()
