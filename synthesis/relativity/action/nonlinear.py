"""Recompute the DDH binary delay at each date for the common-orbit examples."""

import copy
import numpy as np
from astropy import units as u
from . import tracks as t, covariance as c, refit as f, beam, epochs


def check(base, ts, delay):
    with np.load(t.BUILD / "arrivals.npz") as data:
        a = dict(data)
    original = base.binarymodel_delay(ts, delay).to_value(u.s)
    nuisance, obs, response, basis = t.arrays(a)
    blocks = {k: c.calibration(a, k) for k in ("L", "S")}
    whiten = c.noise(blocks, 1, None)
    I = epochs.stellar_table("stress", "smooth", 120, 32768)[0]
    for k in (2, 4):
        p = f.grid(k, 129)
        i = -1 - 129 + 32
        p = {
            key: np.array([value[i]]) if isinstance(value, np.ndarray) else value
            for key, value in p.items()
        }
        for name in ("alternate", "reference"):
            v = f.model(p, name, I, np.zeros((1, 8)), 13.85, True)[2]
            shift = np.clip(v @ f.operator(13.85, True), -2, 2)
            q, rate, w = f.model(p, name, I, shift, 13.85, True)
            model = copy.deepcopy(base)
            for col, dx in zip(t.COLS[2:], (w[0, :13] * t.UNIT)[2:]):
                getattr(model, col).value += dx
            model.binarymodel_delay(ts, delay)
            inst = model.components["BinaryDDH"].binary_instance
            slow = beam.vary(q, a["mjd"])
            inst.update_input(
                A0=slow["A"][0] * u.us,
                B0=slow["B"][0] * u.us,
                A1=inst.A1 + slow["x"][0] * 1.0e-6 * inst.A1.unit,
                ECC=inst.ECC + slow["e"][0] * 1.0e-6 * u.dimensionless_unscaled,
            )
            direct = inst.DDdelay().to_value(u.s) - original
            fast = obs[:, 2:] @ w[0, 2:13]
            variable = np.sum(response * (w[0, 13:-1].reshape(4, -1) @ basis.T), axis=0)
            delta = np.array(direct - fast - variable, float)
            if np.max(abs(delta)) > 8e-9:
                raise ArithmeticError("nonlinear binary delay")
            y = a["y"] - obs @ w[0, :13] - variable
            year = np.floor((a["mjd"] - 57405) / 365.25)
            scores = []
            for key, r in c.load()["measured"].items():
                mask = np.ones(len(y), bool)
                if key == "gbt":
                    mask = np.char.startswith(a["group"], "GBT_")
                if key.startswith("omit"):
                    mask = year != int(key[-1]) - 1
                s = a["sigma"] if key == "unscaled" else a["sigma"] * a["weights"]
                X = nuisance[mask] / s[mask, None]
                Y = np.column_stack([y, y - delta])[mask] / s[mask, None]
                whiten(mask, X)
                whiten(mask, Y)
                X = X[:, np.any(X, axis=0)]
                X /= np.linalg.norm(X, axis=0)
                residual = Y - X @ np.linalg.lstsq(X, Y, rcond=1e-11)[0]
                z = np.sum(residual**2, axis=0) - np.sum(r[13:, -1] ** 2)
                np.testing.assert_allclose(z[0], t.stat(w, r)[0], atol=1e-6, rtol=0.0)
                scores.append(z)
            linear, direct = np.array(scores).T
            print(
                "moving",
                k,
                name,
                max(abs(delta)) * 1e9,
                max(abs(direct - linear)),
                max(direct),
            )
            if max(abs(direct - linear)) > 0.1 or max(direct) > 22.362:
                raise ArithmeticError("nonlinear timing score")
