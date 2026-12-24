"""Find positive weights for a finite Cauchy inequality. Verification needs only the standard library."""

import json
import numpy as np
from scipy.optimize import minimize
from ..material_channels import measurements
from . import supply
from .contact import DATA


def weights(count, kind):
    obs, y, budgets = supply.analyze(
        count, kind, measurements.calibration(count, kind), return_inputs=True
    )
    y = np.asarray(y)
    m = np.array([max(0.0, q["s_lower"] ** 0.5 - q["tail_norm"]) for q in obs])
    result = {}
    for name, budget in budgets.items():
        b2 = (np.array(budget) ** 2).sum(axis=1)
        n = len(m)

        def evaluate(z):
            t, u = z[:n], np.exp(z[n:])
            gram = (y / u) @ y.T
            a = t @ m
            dt = abs(gram) @ t
            d = t @ dt
            if d <= 0:
                return 0.0, np.zeros_like(z)
            rhs = a * a / d - b2 @ (u - 1)
            grad_t = 2 * a / d * (m - a / d * dt)
            signed = np.outer(t, t) * np.sign(gram)
            grad_w = (a / d) ** 2 * (y * (signed @ y)).sum(axis=0) / u - b2 * u
            return -rhs, -np.r_[grad_t, grad_w]

        candidates = []
        for cut, ramp in ((12, 3.0), (20, 5.0), (9, 2.0)):
            start = np.r_[
                m / m.max(), np.clip((np.arange(y.shape[1]) - cut) / ramp, 0, 18)
            ]
            fit = minimize(
                evaluate,
                start,
                jac=True,
                method="L-BFGS-B",
                bounds=[(0, 20)] * n + [(0, 18)] * len(b2),
                options={"maxiter": 1000, "ftol": 1e-13, "gtol": 1e-9, "maxls": 45},
            )
            candidates.append(fit)
        best = min(candidates, key=lambda v: v.fun)
        result[name] = dict(
            angle_weights=best.x[:n].tolist(), wave_weights=np.exp(best.x[n:]).tolist()
        )
    return result


if __name__ == "__main__":
    d = {str(n): {k: weights(n, k) for k in ("raw", "coulomb")} for n in (34, 36)}
    (DATA / "dual_weights.json").write_text(
        json.dumps(d, indent=2, allow_nan=False) + "\n"
    )
