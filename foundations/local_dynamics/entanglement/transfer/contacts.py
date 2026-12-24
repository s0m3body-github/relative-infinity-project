"""Two sequential readouts and a delayed joint readout of two old partners."""
from math import cos, sin, sqrt, radians
import numpy as np
from .records import residual

X = np.array([[0, 1], [1, 0]])
Y = np.array([[0, -1j], [1j, 0]])
Z = np.diag([1, -1])
I = np.eye(2)
BELL = np.array([[1, 0, 0, -1], [1, 0, 0, 1],
                 [0, 1, 1, 0], [0, 1, -1, 0]]) / sqrt(2)
SIGNS = np.array([[-1, 1, 1], [1, -1, 1], [1, 1, -1], [-1, -1, -1]])
# Setting, angle width (radians), observed CHSH for each of the two readers.
DATA = {"hu": (radians(18.4), 0., (2.20, .02), (2.17, .02)),
        "schiavon1": (1.049, .002, (2.125, .003), (2.096, .003)),
        "schiavon2": (1.053, .002, (2.114, .003), (2.064, .003))}


def tickets(p, bits):
    return round(p * 2**bits) / 2**bits if bits else p


def pointer(p, q):
    return p-q, sqrt(p*q)+sqrt((1-p)*(1-q))


def scores(g, f):
    return 2*sqrt(2)*g, sqrt(2)*(1+f)


def matrix_scores(p, q):
    # Independent reference, direct trace in the positive-polarization frame.
    rho = np.outer(BELL[1], BELL[1])
    out = np.zeros_like(rho)
    first = second = 0.
    for a, b in ((sqrt(2)*X, X), (sqrt(2)*Z, Z)):
        for s, t, sign in ((p, q, 1), (1-p, 1-q, -1)):
            k = (sqrt(s)*(I+b)+sqrt(t)*(I-b))/2
            op = np.kron(I, k)
            branch = op @ rho @ op.T
            first += sign * np.trace(branch @ np.kron(a, I))
            out += branch/2
    for b in (X, Z):
        second += np.trace(out @ np.kron(sqrt(2)*b, b))
    return first, second


def experiment(name, theta, bits):
    p, q = ((cos(theta)**2, sin(theta)**2) if name == "hu"
            else (1., cos(theta)**2))
    g, f = pointer(tickets(p, bits), tickets(q, bits))
    models = {k: scores(g, v) for k, v in
              dict(erase=0., lottery=1-g, overlap=f,
                   gain_only=sqrt(max(0., 1-g*g))).items()}
    models["matrix"] = matrix_scores(p, q)
    return models


def sequential(bits):
    reports, calibration = {}, {}
    for name, (t, u, a, b) in DATA.items():
        key = name.rstrip("12")
        models = experiment(name, t, bits)
        # One gain estimated from the first S1 per apparatus, also applied to the second run.
        if key not in calibration:
            calibration[key] = a[0]/models["matrix"][0]
        visibility = min(1., calibration[key])
        rows = {}
        for label, (s1, s2) in models.items():
            rows[label] = dict(first=residual(s1, a), second=residual(s2, b),
                               scaled_first=residual(visibility*s1, a),
                               scaled_second=residual(visibility*s2, b))
        low = a[0]-2*a[1] + 2*(b[0]-2*b[1]) - 4*sqrt(2)
        reports[name] = dict(lottery_margin_low=low, calibrated_raw=calibration[key],
                             predictions=rows, angle_edges=[experiment(name, t+j*u, bits)
                             for j in (-2, 2)] if u else [])
        if key == "hu":
            reports[name]["source_only"] = [
                [residual(s*v, o) for s, o in zip(models["matrix"], (a, b))]
                for v in (.981, .995, 1.)]
    return reports


def branches(axis, product, v, bits):
    # The two complementary ticket counts sum to half, including on finite grids.
    rich = tickets((1+v)/4, bits)
    return np.where(SIGNS[:, axis]*product > 0, rich, .5-rich)


def trace_weights(axis, product, v):
    # Endpoints already measured on singlets. Their two partners have opposite spins.
    b = (X, Y, Z)[axis]
    partners = np.kron((I-b)/2, (I-product*b)/2)
    return np.diag(BELL @ (v*partners+(1-v)*np.eye(4)/4) @ BELL.T).real


def swap(v, bits):
    corr = []
    for axis in range(3):
        mass = []
        for ab in (1, -1):
            w = branches(axis, ab, v, bits)
            mass.append([w[0], w[:2].sum()])
        a, b = map(np.array, mass)
        corr.append((a-b)/(a+b))
    return (1 + SIGNS[0] @ np.array(corr))/4


def reassignment(bits):
    observed = ((.681, .034), (.421, .029))
    rows = {}
    for mode, v, resolution in (("lost", 0., bits), ("records", .605, bits),
                                ("ideal", 1., bits), ("reference", .605, 0)):
        values = swap(v, resolution)
        rows[mode] = dict(bell=residual(values[0], observed[0]),
                          separable=residual(values[1], observed[1]),
                          contrast=values[0]-values[1])
    return rows
