"""Simultaneous position and spectral prediction for S2, with nonlinear refits."""

import sys
import numpy as np
from scipy.linalg import block_diag
from scipy.optimize import least_squares
from scipy.spatial.distance import cdist
from rip_queue.progress import report
from rip_queue.science import evidence, verdict
from . import fit, observations

CASES = ["primary", "correlated", "flagged"] + [f"frame-{i}" for i in range(8)]
BLOCKS = dict.fromkeys(CASES, 16)
BLOCKS.update(primary=128, correlated=64)
SIZE = 32


def configuration(case):
    if case not in CASES:
        raise ValueError(case)
    ast = None
    if case.startswith("frame"):
        ast = list(observations.reference_frames().values())[int(case[-1])]
    return fit.Calibration(
        correlation=0.0 if case == "primary" else 0.55,
        astrometry=ast,
        keep_confused=case == "flagged",
    )


def covariance(a, case):
    pos = np.column_stack([a.x, a.y])
    rho = 0.0 if case == "primary" else 0.55
    corr = (1 - rho) * np.eye(a.na) + rho * np.exp(-cdist(pos, pos) / 28.0)
    return block_diag(
        corr * np.outer(a.sx, a.sx), corr * np.outer(a.sy, a.sy), np.diag(a.sv**2)
    )


def estimate(a, amp, start):
    # Profile six frame/velocity coefficients on the early dates at every trial.
    sol = least_squares(
        lambda p: a.evaluate(p, amp, False)[0],
        start,
        bounds=fit.LIMITS,
        x_scale="jac",
        diff_step=1.5e-6,
        max_nfev=100,
        ftol=1.0e-10,
        xtol=1.0e-10,
    )
    if not sol.success or np.any(sol.active_mask):
        raise ArithmeticError("Unresolved orbit fit or parameter boundary")
    return sol.x, a.evaluate(sol.x, amp, False)[1]


def project(a, par, coeff, amp, reference=False, full=False):
    x, y, v, exchange, gr, _, _ = fit.orbit(par, a.dates, a.rtol)
    t = a.dates[: a.na]
    vx = (
        v[a.na :]
        + amp * (gr if reference else exchange)[a.na :]
        + coeff[4]
        + a.nirc * coeff[5]
    )
    ra = x[: a.na] + coeff[0] + coeff[1] * t
    dec = y[: a.na] + coeff[2] + coeff[3] * t
    return np.r_[ra, dec, vx] if full else np.r_[ra[~a.a], dec[~a.a], vx[~a.b]]


def observed(a):
    return np.r_[a.x[~a.a], a.y[~a.a], a.v[~a.b]]


def batch(case, block, size=SIZE, *, estimator=estimate):
    a = configuration(case)
    training = a.obs.copy()
    L = np.linalg.cholesky(covariance(a, case))
    # Seed pairs across the clock and omitted-clock worlds and matched reference frames.
    rng = np.random.default_rng([17082018, block])
    noises = rng.standard_normal((size, len(L))) @ L.T
    result = {}
    for k, amp in enumerate([1, 0]):
        a.obs = training
        par, c = estimator(a, amp, fit.START)
        actual = observed(a)
        prediction = project(a, par, c, amp)
        ref = project(a, par, c, amp, reference=True)
        truth = project(a, par, c, amp, full=True)
        model = a.white(*np.split(truth, [a.na, 2 * a.na]))
        rows = []
        for j, z in enumerate(noises):
            dx, dy, dv = np.split(z, [a.na, 2 * a.na])
            a.obs = model + a.white(dx, dy, dv)
            try:
                new, lin = estimator(a, amp, par)
                delta = (
                    project(a, new, lin, amp)
                    - prediction
                    - np.r_[dx[~a.a], dy[~a.a], dv[~a.b]]
                )
                if not np.all(np.isfinite(delta)):
                    raise ArithmeticError("Nonfinite prediction")
                rows.append(
                    dict(error=delta.tolist(), orbit=new.tolist(), frame=lin.tolist())
                )
            except ArithmeticError as exc:
                rows.append(dict(unresolved=str(exc)))
            report(k * size + j + 1, 2 * size, "nonlinear orbit refits")
        result[str(amp)] = dict(
            orbit=par.tolist(),
            frame=c.tolist(),
            measured=actual.tolist(),
            forecast=prediction.tolist(),
            standard=ref.tolist(),
            draws=rows,
        )
    return dict(case=case, block=block, models=result)


def scores(residual, errors):
    # Disjoint Monte Carlo blocks for the metric and its empirical reference tail.
    n = len(errors) // 2
    sky = len(residual) - 19
    result = {}
    groups = dict(joint=slice(None), astrometry=slice(0, sky), spectra=slice(sky, None))
    for group, idx in groups.items():
        cov = np.cov(errors[:n, idx].T)
        values = np.vstack([residual[idx], errors[n:, idx]])
        d = np.sum(values * np.linalg.solve(cov, values.T).T, axis=1)
        result[group] = dict(
            squared=float(d[0]),
            tail=float((1 + np.sum(d[1:] >= d[0])) / len(d)),
            threshold=float(np.quantile(d[1:], 0.95)),
            n_fit=n,
            n_score=len(d) - 1,
        )
        if group == "joint":
            result["covariance"] = cov.tolist()
            result["mean_bootstrap_error"] = np.mean(errors, axis=0).tolist()
    return result


def reduce_case(packets):
    if not packets:
        raise ValueError("No refits")
    case = packets[0][0]["case"]
    packets = sorted(packets, key=lambda x: x[0]["block"])
    if [p for p, f in packets] != [
        dict(case=case, block=i) for i in range(BLOCKS[case])
    ]:
        raise ValueError("Missing or repeated refit panel")
    fits = {}
    for amp in ("1", "0"):
        nominal = None
        draws = []
        unresolved = []
        for p, f in packets:
            raw = f["orbit.json"]
            if raw["case"] != case or raw["block"] != p["block"]:
                raise ValueError("Mismatched refits")
            m = raw["models"][amp]
            if nominal is None:
                nominal = {k: v for k, v in m.items() if k != "draws"}
            if len(m["draws"]) != SIZE:
                raise ValueError("Incomplete block")
            for key in ("measured", "forecast", "standard"):
                if not np.allclose(
                    nominal[key], m[key], rtol=0, atol=0.1 if key != "measured" else 0
                ):
                    raise ValueError("Cross-host fit discrepancy")
            for j, row in enumerate(m["draws"]):
                if "error" in row:
                    draws.append(row["error"])
                else:
                    unresolved.append([p["block"], j])
        signed = np.subtract(nominal["forecast"], nominal["measured"])
        standard = np.subtract(nominal["standard"], nominal["measured"])
        if not np.allclose(standard, signed, rtol=0, atol=1e-8):
            raise ValueError("Clock implementations disagree")
        fits[amp] = dict(
            **nominal,
            signed=signed.tolist(),
            standard_signed=standard.tolist(),
            unresolved=unresolved,
            score=None if unresolved else scores(signed, np.asarray(draws)),
        )
    return dict(case=case, fits=fits)


def accepted(result):
    score = result["fits"]["1"]["score"]
    return bool(score and score["joint"]["tail"] >= 0.05)


def main(action, *args):
    if action == "fit":
        report(0, SIZE * 2, "nonlinear orbit refits")
        evidence("orbit", batch(args[0], int(args[1])))
        verdict("diagnostic")
        return
    from rip_queue.parallel_reductions import parents

    if action == "panel":
        packets, hashes = parents("s2-joint-fit")
        result = reduce_case(packets)
        if result["case"] != args[0]:
            raise ValueError("Wrong calibration")
        evidence("panel", dict(result, inputs=hashes))
        verdict("diagnostic" if accepted(result) else "gap")
    elif action == "score":
        packets, hashes = parents("s2-joint-panel")
        panels = {p["case"]: f["panel.json"] for p, f in packets}
        if sorted(panels) != sorted(CASES) or any(
            k != v["case"] for k, v in panels.items()
        ):
            raise ValueError("Missing frame")
        evidence(
            "joint",
            dict(
                panels=panels,
                inputs=hashes,
                meaning="S2. Pre-2018 training only. Positions in mas, then velocities in km/s. Signed prediction minus observation. Same leading clock prediction and shared 1PN orbit.",
            ),
        )
        verdict("pass" if accepted(panels["primary"]) else "gap")
    else:
        raise ValueError(action)


if __name__ == "__main__":
    main(*sys.argv[1:])
