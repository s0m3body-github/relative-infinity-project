"""Worst-case error with an adjustable or induced binding response."""
from itertools import combinations
from flint import arb, arb_mat, ctx
import numpy as np
from scipy.optimize import linprog

from .. import poles
from ..response import certificate as c
from .contact import prepare


def interval_rows(mode):
    # d log(lambda_j)/2 is common across the external contacts. The factor
    # multiplying each mass slope follows by differentiating A and L separately.
    a = [arb(m) for m in c.MASSES]
    b, eta = arb(".8"), arb(".01")
    inv = sum(1/m**2 for m in a)
    total = sum((1+j*eta)**2 for j in c.SIGNS)
    product = inv*total/(b*b*c.calibration()**2)
    g = 2/(1+(1+4*product).sqrt())
    scale = -(1-g)/(2*g)
    tied = [scale*sum(1/m**4 for m in a)/inv,
            *(scale*(1+j*eta)**2/(b*b*total) for j in c.SIGNS)]
    rows = []
    for mass in c.MASSES:
        for index, level in enumerate(c.levels(mass)):
            neutral = [arb(0), arb(0)]
            neutral[index] = level.y
            legs = [level.x, *neutral]
            z = level.row[2]
            if mode == "free":
                rows.append([*legs, z])
            elif mode == "induced":
                rows.append([x+z*y for x, y in zip(legs, tied)])
            else:
                raise ValueError(mode)
    return rows, tied


def certificate(mode):
    with ctx.workprec(224):
        rows, tied = interval_rows(mode)
        size = len(rows[0])
        candidates = []
        for support in combinations(range(6), size+1):
            # Alternating cofactors give an exact left null vector on this support.
            dual = [(-1)**i*arb_mat([rows[k] for k in support if k != j]).det()
                    for i, j in enumerate(support)]
            if not all(abs(v) > 0 for v in dual):
                continue
            value = sum(dual)/sum(abs(v) for v in dual)
            matrix = arb_mat([rows[j]+[arb(1 if v > 0 else -1)] for j, v in zip(support, dual)])
            solution = matrix.solve(arb_mat([[1]]*(size+1)))
            weights = [solution[i, 0] for i in range(size)]
            residuals = [1-sum(a*b for a, b in zip(row, weights)) for row in rows]
            low = float(abs(value))-1e-10
            high = max(float(abs(x)) for x in residuals)+1e-10
            if (abs(value) > arb(low) and all(abs(x) < arb(high) for x in residuals)
                    and high-low < 1e-8 and low > 0):
                candidates.append(dict(lower=low, upper=high, support=list(support),
                                       dual=list(map(str, dual)), bound=str(abs(value)),
                                       weights=list(map(str, weights)), errors=list(map(str, residuals))))
        if not candidates:
            raise ArithmeticError("no narrow simultaneous primal and dual bounds")
        return dict(**min(candidates, key=lambda x: x["upper"]), tied=list(map(str, tied)),
                    rows=[list(map(str, row)) for row in rows], flags=[])


def linear_program(mode):
    """Independent floating-point quadrature and full matrix differentiation."""
    cat, _, _, d = prepare(3)
    rows, scale_errors = [], []
    for (i, j), mass, derivative in zip(cat.legs, cat.masses, d):
        a, b = cat.particles[[i, j]]
        strength = cat.contact[i, j]
        z, w = poles.nodes(384)
        s = mass*mass
        denom = z*a*a+(1-z)*b*b-s*z*(1-z)
        norm = (w/denom**2)@(z*(1-z))
        x = (w/denom**2)@z/(2*s*norm)
        y = (w/denom**2)@(1-z)/(2*s*norm)
        binding = -1/(s*norm*strength)
        scale_errors.append(abs(2*(a*a*x+b*b*y)+binding-1))
        legs = np.array([x, y if j == 3 else 0., y if j == 4 else 0.])
        tied = np.array([sum(derivative[:3]), *derivative[3:]])/(2*strength)
        rows.append(np.r_[legs, binding] if mode == "free" else legs+binding*tied)
    x = np.array(rows)
    lhs = np.column_stack((np.vstack((x, -x)), -np.ones(12)))
    opt = linprog([0.]*x.shape[1]+[1.], A_ub=lhs, b_ub=np.repeat([1., -1.], 6),
                  bounds=(None, None), method="highs",
                  options={"primal_feasibility_tolerance": 1e-10,
                           "dual_feasibility_tolerance": 1e-10})
    if not opt.success:
        raise ArithmeticError(opt.message)
    return dict(value=float(opt.fun), weights=opt.x[:-1].tolist(), rows=x.tolist(),
                errors=(1-x@opt.x[:-1]).tolist(), scaled=float(max(scale_errors)),
                flags=["homogeneity"] if max(scale_errors) > 1e-9 else [])
