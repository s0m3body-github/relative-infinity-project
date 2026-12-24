"""Re-estimate the omitted IRS 15NE frame with centered derivatives and smaller integration errors."""

from functools import partial
import sys
import numpy as np
from scipy.optimize import least_squares
from rip_queue.science import evidence, verdict
from .. import joint, fit

METHODS = {"central": (2e-12, 1e-6), "fine": (3e-13, 3e-7), "shifted": (1e-12, 2e-6)}
CASE = "frame-3"


def estimate(a, amp, start, method):
    a.rtol, diff = METHODS[method]
    if method == "shifted" and start is fit.START:
        start = (4.12, 8.15, 16.05, 0.884, 18.375, 134.25, 66.1, 227.3)
    sol = least_squares(
        lambda p: a.evaluate(p, amp, False)[0],
        start,
        bounds=fit.LIMITS,
        x_scale="jac",
        jac="3-point",
        diff_step=diff,
        ftol=2e-12,
        xtol=2e-12,
        max_nfev=130,
    )
    if not sol.success or np.any(sol.active_mask):
        raise ArithmeticError("Unresolved fit")
    return sol.x, a.evaluate(sol.x, amp, False)[1]


def assess(packets):
    expected = {(m, i) for m in METHODS for i in range(joint.BLOCKS[CASE])}
    if (
        len(packets) != len(expected)
        or {(p["method"], p["block"]) for p, f in packets} != expected
    ):
        raise ValueError("Missing or repeated replay inputs")
    results = {}
    for m in METHODS:
        rows = [
            (dict(case=CASE, block=p["block"]), f)
            for p, f in packets
            if p["method"] == m
        ]
        results[m] = joint.reduce_case(rows)
    spread = {}
    for k in ("0", "1"):
        entries = [f["orbit.json"]["models"][k] for p, f in packets]
        if any(m["measured"] != entries[0]["measured"] for m in entries):
            raise ValueError("Different measurements")
        spread[k] = {}
        for key in ("forecast", "standard"):
            delta = np.ptp([m[key] for m in entries], axis=0)
            spread[k][key] = [float(delta[:-19].max()), float(delta[-19:].max())]
    stable = all(max(x) <= 0.1 for v in spread.values() for x in v.values())
    resolved = all(m["score"] for r in results.values() for m in r["fits"].values())
    return dict(
        panels=results,
        spread=spread,
        stable=stable,
        resolved=resolved,
        passed=bool(
            stable and resolved and all(joint.accepted(r) for r in results.values())
        ),
    )


def main(action, *args):
    if action == "fit":
        method, i = args
        evidence(
            "orbit",
            joint.batch(CASE, int(i), estimator=partial(estimate, method=method)),
        )
        verdict("diagnostic")
    elif action == "score":
        from rip_queue.parallel_reductions import parents

        packets, hashes = parents("s2-precision-fit")
        out = assess(packets)
        evidence("repair", dict(out, inputs=hashes))
        verdict("pass" if out["passed"] else "gap")
    else:
        raise ValueError(action)


if __name__ == "__main__":
    main(*sys.argv[1:])
