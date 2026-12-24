"""Independent, floating-point cross-checks using site matrices and whitened fits."""
import csv
from fractions import Fraction
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent


def rows(name, where="results"):
    with (ROOT / where / (name + ".csv")).open() as f:
        return list(csv.DictReader(f))


def ring_checks():
    # Build the full eight-site Hamiltonian, then select the mode by its site amplitudes.
    n = 4
    angle_index = np.arange(n)*2*np.pi/n
    for row in rows("finite_field_squares"):
        h = float(row["hopping_ratio"])
        inner_phi = 2*np.arctan(float(Fraction(row["inner_half_tangent"])))
        outer_phi = 4*inner_phi
        matrix = np.zeros((2*n,2*n), dtype=complex)
        for layer, (hop, phase) in enumerate([(1,outer_phi),(h,inner_phi)]):
            for k in range(n):
                i, j = n*layer+k, n*layer+(k+1)%n
                matrix[j,i] = -hop*np.exp(1j*phase)
                matrix[i,j] = np.conj(matrix[j,i])
                matrix[i,i] = 7*layer
        for i in range(n):
            matrix[i,i+n] = matrix[i+n,i] = 12
        lower = []
        for winding in (1,-1):
            wave = np.exp(1j*winding*angle_index)/np.sqrt(n)
            projector = np.kron(np.eye(2),wave[:,None])
            block = projector.conj().T @ matrix @ projector
            np.testing.assert_allclose(matrix @ projector,projector @ block,atol=1e-13)
            lower.append(np.linalg.eigvalsh(block)[0])
        finite_ratio = abs(lower[0]-lower[1])/(4*outer_phi)
        np.testing.assert_allclose(finite_ratio,float(row["secant_lo"]),rtol=0,atol=2e-11)
    for row in rows("polygon_refinement"):
        value = np.cos(np.pi/int(row["N"]))**2
        np.testing.assert_allclose(value,float(row["moment_lo"]),rtol=0,atol=5e-15)
    for row in rows("quantum_flux_doublet"):
        flux = 2*np.arctan(float(Fraction(row["flux_half_tangent"])))
        external = 2*np.arctan(float(Fraction(row["field_half_tangent"])))
        gap = float(Fraction(row["gap_over_E"]))
        h0=np.array([[0,gap/2],[gap/2,0]])
        coupling=np.diag(np.sin([external+flux,external-flux]))
        low = [np.linalg.eigvalsh(h0+s*coupling)[0] for s in (-1,1)]
        np.testing.assert_allclose(low[1]-low[0],float(Fraction(row["exact_split_over_E"])),atol=3e-15,rtol=0)


def regression_check():
    raw = rows("fan_fields","inputs")
    labels = [r["B_T"] for r in raw]
    corr_table = rows("fan_cavity_correlations","inputs")
    corrs = np.array([[float(r[k.replace("4.078","4.077")]) for k in labels] for r in corr_table])
    cav = np.array([float(r["cavity_u_ppt"]) for r in raw])
    common = [r for r in rows("fan_common_budget","inputs") if r["role"]=="common"]
    covariance = np.diag([float(r["stat_u_ppt"])**2 for r in raw])
    covariance += corrs*np.outer(cav,cav) + sum(float(r["u_ppt"])**2 for r in common)
    L = np.linalg.cholesky(covariance)
    y = np.array([float(r["raw_ppt"])+float(r["cavity_ppt"]) for r in raw])
    y += sum(float(r["shift_ppt"]) for r in common)
    B = np.array(labels,dtype=float)
    design=np.column_stack([np.ones(len(B)), B**2-25])
    X, target = np.linalg.solve(L,design), np.linalg.solve(L,y)
    beta = np.linalg.lstsq(X,target,rcond=None)[0]
    std = np.sqrt(np.diag(np.linalg.inv(X.T @ X)))
    chi2 = np.linalg.norm(target-X@beta)**2
    result=next(r for r in rows("fan_field_fits") if r["fit"]=="quadratic")
    observed=[float(result[k]) for k in ["intercept_ppt","slope_ppt_per_T2","intercept_u_hi","slope_u_hi","chi2"]]
    np.testing.assert_allclose([*beta,*std,chi2],observed,rtol=0,atol=3e-12)


if __name__=="__main__":
    ring_checks()
    regression_check()
    print("Independent site-matrix, flux-doublet, polygon and whitened-regression checks passed.")
