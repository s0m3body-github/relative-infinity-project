"""Full probability program, without inserting a formula for the BC correlations."""
from itertools import product
import math
import numpy as np
from scipy.optimize import linprog

from . import bounds

AXIS = sorted([k/10 for k in range(11)] + [1/math.sqrt(2), 1-1/math.sqrt(2), .4999, .5001])
TOL = 1e-8


def solve(b, c, *, forbid=False, zero_triple=False):
    # Probability index is xyz followed by the three bits for the outcome signs.
    # Columns 64..79 majorize each absolute change, column 80 bounds each TV.
    bits = tuple(product(range(2), repeat=3))
    pairs = tuple(product(range(2), repeat=2))
    eq, rhs, le = [], [], []
    for h, (x, y, z) in enumerate(bits):
        norm = np.zeros(81)
        norm[8*h:8*h+8] = 1
        eq.append(norm)
        rhs.append(1.)
        for k, wanted in enumerate((0., 0., 0., b*(-1)**(x*y), c*(-1)**(x*z), 0.)):
            if k == 5 and not zero_triple:
                continue
            row = np.zeros(81)
            for i, out in enumerate(bits):
                a, u, v = (2*q-1 for q in out)
                row[8*h+i] = (a, u, v, a*u, a*v, a*u*v)[k]
            eq.append(row)
            rhs.append(wanted)
    for yz in range(4):
        for uv in range(4):
            for sign in (-1, 1):
                row = np.zeros(81)
                for x, a in pairs:
                    row[32*x+8*yz+4*a+uv] = sign*(-1)**x
                row[64+4*yz+uv] = -1
                le.append(row)
        row = np.zeros(81)
        row[64+4*yz:68+4*yz] = .5
        row[-1] = -1.
        le.append(row)
    cost = np.zeros(81)
    cost[-1] = 1.
    result = linprog(cost, A_ub=le, b_ub=np.zeros(len(le)), A_eq=eq, b_eq=rhs,
                     bounds=[(0., 1.)]*80+[(0., 0. if forbid else 1.)], method="highs",
                     options={"primal_feasibility_tolerance":1e-10,
                              "dual_feasibility_tolerance":1e-10})
    if result.status == 2 and forbid:
        return None
    if not result.success:
        raise ArithmeticError(result.message)
    table = {setting:{tuple(2*q-1 for q in out):float(result.x[8*h+i])
                      for i, out in enumerate(bits)} for h, setting in enumerate(bits)}
    residual = float(max(abs(np.dot(eq,result.x)-rhs).max(), np.dot(le,result.x).max(),
                         abs(bounds.verify(table, b, c, zero_triple)-result.fun)))
    return dict(distance=float(result.fun), residual=residual)


def check(b, c):
    unconstrained = solve(b, c)
    zero = solve(b, c, zero_triple=True)
    strict = solve(b, c, forbid=True)
    analytic = max(0., b+c-1)
    witness = bounds.verify(bounds.construct(b,c), b,c, True)
    error = max(abs(analytic-witness), *(max(abs(r["distance"]-analytic), r["residual"])
                                        for r in (unconstrained, zero)))
    feasible = strict is not None
    if feasible:
        error = max(error, strict["residual"], abs(strict["distance"]))
    return dict(b=b,c=c, analytic=analytic, unrestricted=unconstrained["distance"],
                zero_triple=zero["distance"], no_signal=feasible, error=error,
                passed=error <= TOL and feasible == (analytic <= TOL))


def summarize(rows):
    if [(r["b"],r["c"]) for r in rows] != list(product(AXIS,repeat=2)):
        raise ValueError("Incomplete contrast grid")
    return dict(cases=len(rows), max_error=max(r["error"] for r in rows),
                feasible=sum(r["no_signal"] for r in rows),
                flags=[[r["b"],r["c"]] for r in rows if not r["passed"]])


if __name__ == "__main__":
    import json
    rows = [check(b,c) for b,c in product(AXIS, repeat=2)]
    result = summarize(rows)
    print(json.dumps(dict(summary=result, rows=rows), indent=2, allow_nan=False))
    if result["flags"]:
        raise SystemExit(1)
