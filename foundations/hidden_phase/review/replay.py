"""Recompute the sampled spectral branch and the held-out frequency fits.

Use NumPy and SciPy. The two inputs are the initial profile and recorded
complex samples. For rigorous contour counts use ../verify.py separately.
"""
import gzip
import json
from pathlib import Path

import numpy as np
from scipy.integrate import quad, solve_ivp

DATA = Path(__file__).parent / "data"


def bump(x):
    return np.exp(-1 / (1 - (x/4)**2)) if abs(x) < 4 else 0.


def check(ok, name):
    if not ok:
        raise ValueError(name)


K = np.sqrt(.8 / quad(lambda x: bump(x)**2, -4, 4, epsabs=1e-14, epsrel=1e-13)[0])


def transfer(z, tol=2e-12):
    z = np.asarray(z)
    d, q = np.sin(z)/2, -1j*np.cos(z/2)*K
    def rhs(x, a):
        u = a.reshape(2, 2, 2, -1)
        w = (q*bump(x))*np.array([1.,.5])[:,None,None,None]*u[:,::-1]
        w[:,1] -= 2*d*u[:,1]
        return w.ravel()
    initial = np.broadcast_to(np.eye(2)[None,:,:,None],(2,2,2,len(z))).astype(complex)
    sol = solve_ivp(rhs,(-4,4),initial.ravel(),method="DOP853",rtol=tol,atol=tol*.02,t_eval=[4.])
    if not sol.success:
        raise ArithmeticError(sol.message)
    c,o = sol.y[:,-1].reshape(initial.shape)
    v = np.exp(-8*d)
    a = o[0,0]**2*c[0,0]+o[0,1]*o[1,0]*c[1,1]*v**2
    b = o[0,0]*(o[0,1]*c[1,0]+o[1,0]*c[0,1])*v
    return a,b


def panel(j):
    angle = j*np.pi/16
    c = np.cos(angle)
    z = .245 + 1j*np.interp(j,[13,13.5,14,14.5,15],[.0655,.0719,.07666,.08013,.0825])
    for step in range(6):
        a,b = transfer(np.r_[z, z+1e-6, z-1e-6])
        val, right, left = np.split(a+b*np.tile(c,3),3)
        deriv = (right-left)/2e-6
        if step!=5:
            z -= val/deriv
    speed = np.tanh(z.imag)
    dv = (1-speed**2)*(b[:len(j)]*np.sin(angle)/deriv).imag
    return [dict(j=float(j[i]),a=float(t.real),h=float(t.imag),Q=float(4*t.real),
                 velocity=float(speed[i]),slope_per_radian=float(dv[i]),
                 inner=float(8*np.arctan(np.tan(t.real/2)*np.tanh(6*np.sin(t.real)))/2.4),
                 residual=float(abs(val[i])),derivative=float(abs(deriv[i]))) for i,t in enumerate(z)]


def branch():
    saved = json.loads((DATA / "branch.json").read_text())
    extra = [14 + sign * 4.**-k for k in range(9) for sign in (-1, 1)]
    grid = np.unique(np.r_[np.linspace(13, 15, 257), extra])
    points = [row for part in np.array_split(grid, 6) for row in panel(part)]
    for current, original in zip(points, saved["rows"], strict=True):
        check(current["j"] == original["j"], "phase grid")
        check(current["residual"] < 1e-10, "root residual")
        for field in ("a", "h", "Q", "velocity", "inner", "derivative", "slope_per_radian"):
            tol = 1e-7 if field in ("derivative", "slope_per_radian") else 1e-9
            check(abs(current[field] - original[field]) < tol, (current["j"], field))
    print("Sampled spectral branch", len(points), "phases")


def temporal():
    expected = json.loads((DATA / "temporal.json").read_text())
    check(not expected["changes_spatial_score"] and not expected["flags"], "diagnostic scope")
    forecasts = json.loads((DATA / "forecast.json").read_text())["groups"]
    slow, fast = sorted(x["centre_rate"] for x in forecasts["15/11"]["predicted"])
    control = min(forecasts["15/0"]["predicted"], key=lambda x: abs(x["velocity"]))
    check(abs(2*np.pi / (fast-slow) - expected["prediction_period"]) < 1e-8, "period")
    t = np.arange(800, 1601)
    training = t < 1200
    cases = set()
    with gzip.open(DATA / "signals.json.gz", "rt") as source:
        signals = json.load(source)
    for row in signals:
        case, mesh = (row["parameters"][k] for k in ("case", "mesh"))
        key = case + "/" + mesh
        check(key not in cases, "duplicate signal")
        cases.add(key)
        forecast = expected["groups"][key]
        a = control["centre_rate"] if case == "single" else slow
        b = a + (fast - slow)
        np.testing.assert_allclose([a, b], forecast["rates"], rtol=0, atol=1e-12)
        signal = np.array(row["real"]) + 1j*np.array(row["imag"])
        check(signal.shape == (801, 18), "expected 9 sites for each field")
        for view, y in (("array", signal), ("centre", signal[:, [4, 13]])):
            for label, freqs in (("first", [a]), ("second", [b]), ("both", [a, b])):
                design = np.exp(-1j*np.outer(t, freqs))
                coeff = np.linalg.lstsq(design[training], y[training], rcond=None)[0]
                error = design @ coeff - y
                ref = forecast["fits"][view][label]
                for split, select in (("train", training), ("held_out", ~training)):
                    relative = np.linalg.norm(error[select]) / np.linalg.norm(y[select])
                    check(abs(relative - ref[split]) < 1e-9, (key, view, label, split))
                np.testing.assert_allclose(np.linalg.norm(coeff, axis=1),
                                           ref["amplitudes"], rtol=0, atol=1e-9)
        centre = forecast["fits"]["centre"]
        print(key, "held-out central errors", *(round(centre[f]["held_out"], 7)
                                                for f in ("first", "second", "both")))
    check(cases == {c + "/" + m for c in ("merged", "linear", "single")
                    for m in ("low", "middle", "high")} == set(expected["groups"]), "coverage")
    print("Temporal fits", len(cases) * 2 * 3, "verified")


if __name__ == "__main__":
    temporal()
    branch()
