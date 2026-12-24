"""Re-estimate each trajectory on the early data. Forecast both reserved observables."""

import sys
import numpy as np
from rip_queue.progress import report
from rip_queue.science import evidence, verdict
from .. import joint, fit
from . import dynamics as d

SIZE = 16
FRAMES = {
    k: 128 if k == "primary" else 48 if k == "correlated" else 16 for k in joint.CASES
}
MUTANTS = ["flat", "quadratic", "reciprocal", "straight", "omitted"]
DESIGN = {"exp": FRAMES, "gr": FRAMES, "mutations": dict.fromkeys(MUTANTS, 64)}


def model(law):
    return ("exp", law) if law in ("straight", "omitted") else (law, "full")


def batch(law, case, block, *, size=SIZE):
    a = joint.configuration(case)
    name, reading = model(law)
    report(0, size + 1, "early orbit fits")
    par, c, pred, train, chi = d.solve(a, name, reading)
    report(1, size + 1, "early orbit fits")
    actual = joint.observed(a)
    F = np.linalg.cholesky(joint.covariance(a, case))
    noise = (
        np.random.default_rng([16122026, block]).standard_normal((size, len(F))) @ F.T
    )
    rows = []
    for j, z in enumerate(noise):
        dx, dy, dv = np.split(z, [a.na, 2 * a.na])
        a.obs = train + a.white(dx, dy, dv)
        try:
            orbit, frame, held, _, chisq = d.solve(a, name, reading, par)
            delta = held - pred - np.r_[dx[~a.a], dy[~a.a], dv[~a.b]]
            if not np.isfinite(delta).all():
                raise ArithmeticError("Nonfinite residual")
            rows.append(
                dict(
                    error=delta.tolist(),
                    angular=d.angular(orbit),
                    orbit=orbit.tolist(),
                    frame=frame.tolist(),
                    chi=chisq,
                )
            )
        except ArithmeticError as exc:
            rows.append(dict(unresolved=str(exc)))
        report(j + 2, size + 1, "early orbit fits")
    return dict(
        block=block,
        case=case,
        law=law,
        chi=chi,
        orbit=par.tolist(),
        frame=c.tolist(),
        angular=d.angular(par),
        prediction=pred.tolist(),
        observed=actual.tolist(),
        draws=rows,
    )


def reduce_panel(law, case, packets, *, size=SIZE, blocks=None, offset=0):
    n = blocks
    if n is None:
        n = FRAMES[case] if law in ("exp", "gr") else DESIGN["mutations"][law]
    rows = []
    for i, (p, f) in enumerate(sorted(packets, key=lambda x: x[0]["block"])):
        x = f["fit.json"]
        if (
            p != dict(block=offset + i, case=case, law=law)
            or any(x[k] != v for k, v in p.items())
            or len(x["draws"]) != size
        ):
            raise ValueError("Wrong block")
        rows.append(x)
    if len(rows) != n or any(r["observed"] != rows[0]["observed"] for r in rows):
        raise ValueError("Wrong orbit count or changed records")
    spread = np.ptp([r["prediction"] for r in rows], axis=0)
    out = {k: v for k, v in rows[0].items() if k not in ("block", "draws")}
    signed = np.subtract(out["prediction"], out["observed"])
    draws = [y for r in rows for y in r["draws"]]
    missing = [i for i, y in enumerate(draws) if "error" not in y]
    out.update(
        signed=signed.tolist(),
        spread=[float(np.max(spread[:-19])), float(np.max(spread[-19:]))],
        unresolved=missing,
        draws=len(draws),
        scored=False,
        passed=False,
    )
    if missing or spread.max() > 0.1:
        return out
    errors = np.array([x["error"] for x in draws])
    score = joint.scores(signed, errors)
    theta = np.array([x["angular"] for x in draws])
    bc = d.critical(model(law)[0])[1]
    out.update(
        scored=True,
        passed=bool(score["joint"]["tail"] >= 0.05),
        score=score,
        angular_quantiles=np.percentile(theta, [2.5, 16, 50, 84, 97.5]).tolist(),
        capture_diameter=2 * bc * out["angular"],
        capture_sd=2 * bc * float(np.std(theta, ddof=1)),
        rms_sky=float(np.mean(signed[:-19] ** 2) ** 0.5),
        rms_velocity=float(np.mean(signed[-19:] ** 2) ** 0.5),
    )
    return out


def combine(study, packets):
    mut = study == "mutations"
    expected = {(k, "primary") if mut else (study, k) for k in DESIGN[study]}
    if {(p["law"], p["case"]) for p, f in packets} != expected or len(packets) != len(
        expected
    ):
        raise ValueError("Wrong panel set")
    summary = {}
    for p, f in packets:
        a = f["panel.json"]
        if any(a[k] != v for k, v in p.items()):
            raise ValueError("Mismatched panel")
        summary[p["law" if mut else "case"]] = {
            k: v for k, v in a.items() if k != "inputs"
        }
    return dict(
        study=study,
        panels=summary,
        unscored=[k for k, s in summary.items() if not s["scored"]],
    )


def main(action, *args):
    if action == "fit":
        law, case, i = args
        evidence("fit", batch(law, case, int(i)))
        verdict("diagnostic")
        return
    from rip_queue.parallel_reductions import parents

    if action == "panel":
        packets, hashes = parents("centre-orbit-fit")
        out = reduce_panel(*args, packets)
        evidence("panel", dict(out, inputs=hashes))
        verdict("pass" if out["passed"] else "gap")
    elif action == "score":
        packets, hashes = parents("centre-orbit-panel")
        out = combine(args[0], packets)
        evidence("orbits", dict(out, inputs=hashes))
        verdict(
            "diagnostic"
            if args[0] == "mutations"
            else "pass" if out["panels"]["primary"]["passed"] else "gap"
        )
    else:
        raise ValueError(action)


if __name__ == "__main__":
    main(*sys.argv[1:])
