"""Fit rounded, published Penning-trap field summaries with rational linear algebra."""
import csv
from fractions import Fraction as F
from pathlib import Path

from gravity.static_fields.compare_static_gravity import root_bounds

HERE = Path(__file__).resolve().parent


def read(name):
    with (HERE / "inputs" / (name + ".csv")).open(newline="") as stream:
        return list(csv.DictReader(stream))


def write(directory, name, fields, rows):
    with (directory / (name + ".csv")).open("w", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(fields.split())
        writer.writerows(rows)


def decimal(value, places=12):
    """Round a rational value to its nearest decimal for a display column."""
    n = round(value * 10**places)
    sign = "-" if n < 0 else ""
    a, b = divmod(abs(n), 10**places)
    return f"{sign}{a}.{b:0{places}d}"


def outward(lo, hi, places=16):
    scale = 10**places
    return decimal(F((lo*scale)//1, scale), places), decimal(F(-((-hi*scale)//1), scale), places)


def solve(matrix, rhs):
    """Eliminate a positive definite rational system with several right sides."""
    n = len(matrix)
    rows = [list(row) + list(target) for row, target in zip(matrix, rhs)]
    for j in range(n):
        pivot = rows[j][j]
        if pivot <= 0:
            raise ValueError("Expected a positive pivot in the covariance or design matrix.")
        rows[j] = [v/pivot for v in rows[j]]
        for i in range(n):
            if i != j:
                factor = rows[i][j]
                rows[i] = [a-factor*b for a, b in zip(rows[i], rows[j])]
    return [row[n:] for row in rows]


def dot(u, v):
    return sum(x*y for x,y in zip(u,v))


def fit(cov, x, y, quadratic):
    cols = [[F(1)]*len(x)]
    if quadratic:
        cols.append(x)
    transformed = list(zip(*solve(cov, list(zip(*cols, y)))))
    normal = [[dot(col, inv) for inv in transformed[:-1]] for col in cols]
    rhs = [[dot(col, transformed[-1])] + [F(i == j) for j in range(len(cols))]
           for i, col in enumerate(cols)]
    results = solve(normal, rhs)
    beta = [row[0] for row in results]
    variance = [row[1+i] for i, row in enumerate(results)]
    residuals = [yi - dot(beta, row) for yi, row in zip(y, zip(*cols))]
    chi2 = dot(residuals, [a[0] for a in solve(cov, [[r] for r in residuals])])
    return beta, variance, chi2, residuals, results[0][2] if quadratic else F(0)


def study_fields(directory):
    rows = read("fan_fields")
    common = [r for r in read("fan_common_budget") if r["role"] == "common"]
    shared_var = sum(F(r["u_ppt"])**2 for r in common)
    shift = sum(F(r["shift_ppt"]) for r in common)
    index = [r["B_T"].replace("4.078","4.077") for r in rows]
    correlations = read("fan_cavity_correlations")
    assert [row["figure_B_T"] for row in correlations] == index
    cavity = [F(r["cavity_u_ppt"]) for r in rows]
    stat = [F(r["stat_u_ppt"]) for r in rows]
    x = [F(r["B_T"])**2-25 for r in rows]
    y = [F(r["raw_ppt"])+F(r["cavity_ppt"])+shift for r in rows]
    cov = [[F(correlations[i][key])*cavity[i]*cavity[j]+shared_var+(stat[i]**2 if i==j else 0)
            for j,key in enumerate(index)] for i in range(len(rows))]
    assert all(cov[i][j] == cov[j][i] for i in range(len(rows)) for j in range(len(rows)))
    write(directory, "fan_covariance", "B_T "+" ".join(r["B_T"] for r in rows),
          [[r["B_T"], *[decimal(c,8) for c in row]] for r,row in zip(rows,cov)])
    fits, residual_table = [], []
    def record(label, matrix, keys, quadratic):
        beta, var, chi2, resids, cov_ab = fit(matrix, [x[i] for i in keys], [y[i] for i in keys], quadratic)
        slopes = ["", "", ""] if not quadratic else [decimal(beta[1]), *outward(*root_bounds(var[1],10**16),12)]
        fits.append([label, len(keys), len(keys)-len(beta), decimal(beta[0]),
                     *outward(*root_bounds(var[0],10**16),12), *slopes,
                     decimal(cov_ab) if quadratic else "", decimal(chi2)])
        return resids
    keys = list(range(len(rows)))
    flat = record("constant", cov, keys, False)
    curve = record("quadratic", cov, keys, True)
    independent = [[v if i==j else shared_var for j,v in enumerate(row)] for i,row in enumerate(cov)]
    record("quadratic_independent_cavity", independent, keys, True)
    for omit in keys:
        selected = [i for i in keys if i != omit]
        record("omit_"+rows[omit]["B_T"], [[cov[i][j] for j in selected] for i in selected], selected, True)
    for i,row in enumerate(rows):
        residual_table.append([row["B_T"],decimal(y[i],3),*outward(*root_bounds(cov[i][i],10**16),10),
                               decimal(flat[i]),decimal(curve[i])])
    write(directory,"fan_field_fits","fit n dof intercept_ppt intercept_u_lo intercept_u_hi slope_ppt_per_T2 slope_u_lo slope_u_hi intercept_slope_cov chi2",fits)
    write(directory,"fan_corrected_fields","B_T corrected_ppt u_lo_ppt u_hi_ppt const_resid_ppt quad_resid_ppt",residual_table)
    old=read("hanneke_fields")
    for row in old:
        assert F(row["raw_ppt"])+F(row["cavity_ppt"]) == F(row["corrected_ppt"])
    # Table V lists the shared lineshape explicitly. Use reported totals on the diagonal.
    oldcov=[[F(a["total_u_ppt"])**2 if i==j else F(a["shared_shape_u_ppt"])*F(b["shared_shape_u_ppt"])
             for j,b in enumerate(old)] for i,a in enumerate(old)]
    vals, variances, chi2, _, _=fit(oldcov, [0]*len(old), [F(r["corrected_ppt"]) for r in old], False)
    write(directory,"hanneke_reconstruction","n dof intercept_ppt u_lo_ppt u_hi_ppt chi2",
          [[len(old),len(old)-1,decimal(vals[0]),*outward(*root_bounds(variances[0],10**16),12),decimal(chi2)]])
