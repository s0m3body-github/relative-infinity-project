"""Find ensembles with identical controls and nine identical future readings."""

import argparse
import json
from pathlib import Path
import numpy as np
from scipy import sparse
from scipy.optimize import linprog
from scipy.special import ndtr, ndtri
from .bounds import Pairings, coarsen, covariance, record_witness
from .response import MODES, grid
from ..broadening import line
from ..broadening.study import PREPARATIONS, write


def pulse_profile(n, offset, pi_time, angle):
    p = json.loads(line.CALIBRATION.read_text())
    d, w, _, idx = grid(
        n,
        10,
        p["scan_offset_MHz"][0],
        p["free"]["width_MHz"][0],
        p["free"]["origin_us"][0],
        0,
    )
    omega = 0.5 / pi_time
    f = np.hypot(omega, d - offset)
    profile = (omega / f * np.sin(np.pi * pi_time * angle * f)) ** 2
    return np.add.reduceat(w * profile, idx)


def echo_reference(n, reference_corr):
    """Excited mass in each probe bin under the chosen Gaussian dependence."""
    if reference_corr == 0.0:
        return np.full(n, pulse_profile(n, 0.0, 0.36, 0.5).mean() / n)
    if abs(reference_corr) >= 1:
        raise ValueError("Reference correlation must lie strictly between -1 and 1")
    p = json.loads(line.CALIBRATION.read_text())
    mu = p["scan_offset_MHz"][0]
    sigma = p["free"]["width_MHz"][0]
    d, w, _, _ = grid(n, 14, mu, sigma, p["free"]["origin_us"][0], 0)
    valid = w > 0
    u = (ndtr((d[valid] - mu) / sigma) - ndtr(-7.0)) / (ndtr(7.0) - ndtr(-7.0))
    x = ndtri(np.clip(u, 1.0e-15, 1.0 - 1.0e-15))
    edges = ndtri(np.linspace(0.0, 1.0, n + 1))
    conditional = np.diff(
        ndtr(
            (edges[None, :] - reference_corr * x[:, None])
            / np.sqrt(1.0 - reference_corr**2)
        ),
        axis=1,
    )
    omega = 0.5 / 0.36
    f = np.hypot(omega, d[valid])
    flipped = (omega / f * np.sin(np.pi * 0.18 * f)) ** 2
    return (w[valid] * flipped) @ conditional / n


def freeze_cross_echo(lp, reference_corr=0.0):
    # Within each probe bin the conditional excitation is constant. Specifying
    # all these means therefore fixes every time sample of the predicted echo.
    select = pulse_profile(lp.n, 0.0, 0.36, 0.5)
    h = sparse.kron(select[None, :], sparse.eye(lp.n), format="csr")
    # Row marginals fix the total signal, giving the last constraint for free.
    lp.eq = sparse.vstack([lp.eq, h[:-1]], format="csr")
    lp.rhs = np.r_[lp.rhs, echo_reference(lp.n, reference_corr)[:-1]]


def twin(lp, r, anchor_nine=False, background=0.0):
    ctrl = lp.minimum_band(True)
    if ctrl is None or ctrl.fun > 1 + 1e-8:
        return None, None
    n = lp.n
    # Hold the other four input pairs and B on input 12 fixed across ensembles.
    i = 28
    compare = np.delete(lp.response, i, axis=0)
    rho = covariance(n)
    if r is None:
        compare = np.vstack([compare, rho])
    block = sparse.block_diag([lp.eq, lp.eq], format="csr")
    equal = sparse.vstack([block, np.hstack([compare, -compare])], format="csr")
    rhs = np.r_[lp.rhs, lp.rhs, np.zeros(len(compare))]
    eq = sparse.hstack([equal, np.zeros((len(rhs), 1))], format="csr")
    gap = lp.response[i] - lp.response[33]
    signals, limits = lp.ub, lp.limit
    if anchor_nine:
        ix = [j for j in range(24, 34) if j != i]
        signals = np.r_[signals, lp.response[ix], -lp.response[ix]]
        limits = np.r_[limits, lp.y[ix] + lp.band[ix], -lp.y[ix] + lp.band[ix]]
    if anchor_nine and lp.solve(np.zeros(n * n), signals, limits) is None:
        return None, None
    zeros = sparse.csr_matrix((len(limits), n * n))
    control = sparse.hstack([signals, zeros, np.zeros((len(limits), 1))])
    zero = np.zeros_like(gap)
    ub = sparse.vstack(
        [control, np.array([np.r_[-gap, zero, 1.0], np.r_[zero, gap, 1.0]])],
        format="csr",
    )
    limit = np.r_[limits, 0.0, 0.0]
    # Signed optimum is meaningful even if both predictions must have one sign.
    res = linprog(
        np.r_[zero, zero, -1.0],
        A_eq=eq,
        b_eq=rhs,
        A_ub=ub,
        b_ub=limit,
        bounds=[(background / (n * n), None)] * (2 * n * n) + [(None, None)],
        method="highs-ds",
        options={
            "dual_feasibility_tolerance": 1e-8,
            "primal_feasibility_tolerance": 1e-8,
        },
    )
    if res.status not in (0, 2):
        res = linprog(
            np.r_[zero, zero, -1.0],
            A_eq=eq,
            b_eq=rhs,
            A_ub=ub,
            b_ub=limit,
            bounds=[(background / (n * n), None)] * (2 * n * n) + [(None, None)],
            method="highs-ipm",
            options={
                "presolve": False,
                "primal_feasibility_tolerance": 1e-8,
                "dual_feasibility_tolerance": 1e-8,
            },
        )
    if res.status == 2:
        return None, None
    if not res.success:
        raise RuntimeError(res.message)
    a, b = np.split(res.x[:-1], 2)
    if max(abs(eq @ res.x - rhs)) > 2e-7 or max(ub @ res.x - limit) > 2e-7:
        raise ArithmeticError("Witness residual")
    for x in (a, b):
        if max(abs(lp.c @ x - lp.y[:24]) / lp.band[:24]) > 1.00001:
            raise ArithmeticError("Control residual")
    summary = dict(
        margin=-res.fun,
        A_plus=lp.response[i] @ a,
        A_minus=lp.response[i] @ b,
        B=lp.response[33] @ b,
        plus=gap @ a,
        minus=gap @ b,
        r_plus=rho @ a,
        r_minus=rho @ b,
        control_mismatch=max(abs(lp.c @ (a - b))),
        other_mismatch=max(abs(compare @ (a - b))),
    )
    return summary, {
        "plus": record_witness(lp, a, background),
        "minus": record_witness(lp, b, background),
    }


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--grid", type=Path, required=True)
    p.add_argument("--bins", type=int, default=32)
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--schedule", default="center-0.54")
    p.add_argument("--background", type=float, default=0.0)
    p.add_argument("--band-fraction", type=float, default=1.0)
    p.add_argument("--anchor-nine", action="store_true")
    p.add_argument("--reference-corr", type=float, default=0.0)
    p.add_argument("--echo", action="store_true")
    p.add_argument("--corr", type=float, nargs="*", default=[])
    args = p.parse_args()
    args.out.mkdir(exist_ok=True, parents=True)
    data = np.load(args.grid / (args.schedule + ".npz"))["response"][
        MODES.index("window")
    ]
    rows = []
    saved = []
    for prep, arr in zip(PREPARATIONS, data):
        for r in [None, *args.corr]:
            lp = Pairings(args.bins, coarsen(arr, args.bins), r)
            if not (0 <= args.background <= 1 and 0 < args.band_fraction <= 1):
                raise ValueError("Invalid mixing fraction or repeat-band fraction")
            lp.band *= args.band_fraction
            lp.limit = np.r_[lp.y[:24] + lp.band[:24], -lp.y[:24] + lp.band[:24]]
            if args.echo:
                freeze_cross_echo(lp, args.reference_corr)
            if args.anchor_nine:
                lp.eq = sparse.vstack([lp.eq, lp.response[33]], format="csr")
                lp.rhs = np.r_[lp.rhs, lp.y[33]]
            result, witness = twin(lp, r, args.anchor_nine, args.background)
            settings = dict(
                background=args.background,
                band_fraction=args.band_fraction,
                echo=args.echo,
                echo_reference=args.reference_corr,
                anchor_nine=args.anchor_nine,
                prep=prep,
                schedule=args.schedule,
                mode="window",
                bins=args.bins,
                correlation="same" if r is None else r,
            )
            if result is not None:
                rows.append({**settings, **result})
                saved.append(dict(settings=settings, witnesses=witness))
                print(settings, "margin", result["margin"], flush=True)
            else:
                print(settings, "infeasible", flush=True)
    if rows:
        write(args.out / "twins.csv", rows)
    for v in saved:
        if v["settings"]["prep"] == "pulses":
            name = {0: "paired_ensembles.json", 0.75: "correlated_ensembles.json"}.get(
                v["settings"]["correlation"]
            )
            if name:
                (args.out / name).write_text(json.dumps(v, indent=2) + "\n")
    (args.out / "twins.json").write_text(json.dumps(saved, indent=2) + "\n")
