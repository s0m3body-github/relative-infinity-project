"""One incoming elliptical shear record. L1 alone predicts joint H1 and V1."""

from functools import lru_cache
import sys
import numpy as np
from scipy.stats import f
from rip_queue.science import evidence, verdict
from rip_queue.progress import report
from . import network as n

TILTS = list(range(250, 501, 10))
SIGNS = [-1, 1]
ANGLES = list(range(68, 105))
TARGET = [0, 2]


def samples():
    d = n.archive()
    z = np.array([r["bands"] for r in [d["event"], *d["controls"]]])
    if (
        z.shape != (69, 3, 3, 2)
        or d["filter"]["site"] != "L1"
        or d["filter"]["fit_Hz"] != [65, 85]
    ):
        raise ValueError("Wrong detector archive")
    return (z[..., 0] + 1j * z[..., 1]).transpose(0, 2, 1)


@lru_cache(maxsize=1)
def antennae():
    d = n.archive()
    sky = n.sky_basis(d["ra"], d["dec"], d["gmst"])
    return np.array([n.antenna(d["stations"][s], sky) for s in n.SITES]), np.array(
        [d["stations"][s]["lal_tensor"] for s in n.SITES]
    )


def response(tilt, pa, sign, reference=False):
    # PA is east of north. The second transverse basis vector changes sign in LAL.
    theta = np.pi / 2 - np.deg2rad(pa)
    c = np.cos(tilt)
    a, b = (1 + c * c) / 2, 1j * sign * c
    material, lal = antennae()
    if reference:
        plus, cross = lal.T
        return (a * np.cos(2 * theta) - b * np.sin(2 * theta)) * plus - (
            a * np.sin(2 * theta) + b * np.cos(2 * theta)
        ) * cross
    plus, cross = material[:, :2].T
    return a * (plus * np.cos(2 * theta) + cross * np.sin(2 * theta)) + b * (
        -plus * np.sin(2 * theta) + cross * np.cos(2 * theta)
    )


def ratios(tilt, pa, sign, reference=False):
    r = response(tilt, pa, sign, reference)
    return r[TARGET] / r[1]


def forecast(data, w):
    return w[:, None] * (data[0, 1] - data[1:, 1].mean(axis=0))


def real(x):
    v = np.ravel(x)
    return np.r_[v.real, v.imag]


@lru_cache(maxsize=None)
def threshold(m, d):
    return float(d * (m - 1) / (m - d) * f.ppf(0.95, d, m - d))


def assess(delta, noise, perturb, full):
    z = real(delta)
    b = noise.reshape(len(noise), -1)
    b = np.c_[b.real, b.imag]
    m, d = b.shape
    cov = np.cov(b.T) * (1 + 1 / m)
    cal = cov.copy()
    for vec in perturb:
        cal += np.outer(real(vec), real(vec))
    distance = float(z @ np.linalg.solve(cov, z))
    result = dict(
        distance=distance,
        threshold=threshold(m, d),
        calibrated=float(z @ np.linalg.solve(cal, z)),
    )
    if full:
        # Refitting the mean and covariance with each control omitted avoids self-scoring.
        aux = []
        for i in range(m):
            others = np.delete(b, i, axis=0)
            diff = b[i] - others.mean(axis=0)
            C = np.cov(others.T) * (1 + 1 / (m - 1))
            aux.append(float(diff @ np.linalg.solve(C, diff)))
        result.update(
            residual=z.tolist(),
            covariance=cov.tolist(),
            calibration_covariance=cal.tolist(),
            control_tail_count=sum(v >= distance for v in aux),
        )
    return result


def score(data, w, full=True):
    mean = data[1:].mean(axis=0)
    obs = data[0, TARGET] - mean[TARGET]
    pred = forecast(data, w)
    noise = w[None, :, None] * data[1:, 1:2] - data[1:, TARGET]
    perturb = []
    for site, (gain, phase) in enumerate(((0.07, 3), (0.07, 3), (0.10, 10))):
        x = np.zeros_like(pred, dtype=complex)
        if site == 1:
            x[:] = data[0, 1] * w[:, None]
        else:
            x[TARGET.index(site)] = -data[0, site]
        perturb.extend([gain * x, 1j * np.deg2rad(phase) * x])
    result = {}
    for name, ids in (("joint", [0, 1]), ("H", [0]), ("V", [1])):
        result[name] = assess(
            (pred - obs)[ids], noise[:, ids], [x[ids] for x in perturb], full
        )
    if full:
        result.update(
            prediction=real(pred).tolist(),
            measured=real(obs).tolist(),
            ratio=real(w).tolist(),
            donor=real(data[0, 1] - mean[1]).tolist(),
        )
    return result


def panel(tilt, sign):
    data = samples()
    rows = []
    for i, angle in enumerate(ANGLES):
        nominal = tilt == 350 and angle == 86
        row = dict(angle=angle)
        for ref, label in ((False, "exchange"), (True, "GR")):
            r = response(tilt / 1000, angle, sign, ref)
            out = score(data, r[TARGET] / r[1], nominal)
            if nominal:
                out["incoming"] = real(
                    (data[0, 1] - data[1:, 1].mean(axis=0)) / r[1]
                ).tolist()
            row[label] = out
        rows.append(row)
        report(i + 1, len(ANGLES), "radio position angles")
    return dict(tilt=tilt, sign=sign, rows=rows)


def combine(packets):
    expected = {(i, s) for i in TILTS for s in SIGNS}
    if {(p["tilt"], p["sign"]) for p, f in packets} != expected or len(packets) != len(
        expected
    ):
        raise ValueError("Wrong orientation coverage")
    data = samples()
    mat, _ = antennae()
    controls = {
        key: score(data, w)
        for key, w in {
            "zero": np.zeros(2),
            "breathing": mat[TARGET, 2] / mat[1, 2],
            "identical": np.ones(2),
        }.items()
    }
    reference = {}
    grid = {}
    for sign in SIGNS:
        rows = []
        for p, files in packets:
            if p["sign"] != sign:
                continue
            block = files["orientation.json"]
            if (
                block["sign"] != sign
                or block["tilt"] != p["tilt"]
                or [r["angle"] for r in block["rows"]] != ANGLES
            ):
                raise ValueError("Wrong source angles")
            for r in block["rows"]:
                rows.append(r)
                if p["tilt"] == 350 and r["angle"] == 86:
                    reference[str(sign)] = r
        joint = [r["exchange"]["joint"]["distance"] for r in rows]
        grid[str(sign)] = dict(
            count=len(joint),
            minimum=min(joint),
            maximum=max(joint),
            passes=sum(v <= threshold(68, 12) for v in joint),
            maximum_GR_difference=max(
                abs(r["exchange"]["joint"]["distance"] - r["GR"]["joint"]["distance"])
                for r in rows
            ),
        )
    return dict(
        reference=reference,
        grid=grid,
        controls=controls,
        meaning="Conditional two-site test at a radio orientation. Both handednesses retained. Prediction minus observation. No choice by target fit.",
    )


def main(action, *args):
    if action == "orientation":
        evidence("orientation", panel(*map(int, args)))
    elif action == "score":
        from rip_queue.parallel_reductions import parents

        packets, hashes = parents("gw-one-orientation")
        evidence("joint", dict(combine(packets), inputs=hashes))
    else:
        raise ValueError(action)
    verdict("diagnostic")


if __name__ == "__main__":
    main(*sys.argv[1:])
