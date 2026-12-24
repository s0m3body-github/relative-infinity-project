"""Translate one pair of incident shear components into the three measured GW170817 strains."""

from pathlib import Path
import sys, hashlib
import numpy as np
from scipy import stats
from scipy.stats import qmc
from rip_queue.parallel_reductions import parents
from rip_queue.progress import report
from rip_queue.science import evidence, verdict
from foundations.local_dynamics.contact_clock.waves import network as net

DATA = net.archive()
SITES = [DATA["stations"][s] for s in net.SITES]
FREQ = np.arange(1440, 3681) / 16
C = 299792458.0
SKY = np.array(net.sky_basis(*(DATA[k] for k in ("ra", "dec", "gmst"))))
DELTA = np.array([s["delay_s"] for s in SITES]) - SITES[0]["delay_s"]
MODELS = ("tensor", "arms", "vector", "breathing", "zero")
DIVISIONS = (1, 2, 4)
GAIN = np.array([0.07, 0.07, 0.10])
PHASE = np.deg2rad([3.0, 3.0, 10.0])
STEPS = tuple(range(401))


def load():
    f = Path(__file__).parent / "gw170817.npy"
    if (
        hashlib.sha256(f.read_bytes()).hexdigest()
        != "9128c9a1eda20993ae60935509c56fe9abb1c4b121db4982c0f7ccaabe2da3f9"
    ):
        raise ValueError("strain product checksum")
    arr = np.load(f, allow_pickle=False)
    if arr.shape != (69, 3, len(FREQ)):
        raise ValueError("unexpected data layout")
    return arr


def response(law, slow):
    out = []
    for site in SITES:
        arms = []
        for key, length in zip(("x_arm", "y_arm"), site["arm_length_m"]):
            line, east, north = SKY @ np.asarray(site[key])
            if law == "vector":
                pair = (2 * line * east, 2 * line * north)
            else:
                pair = (east**2 - north**2, 2 * east * north)
            path = np.ones(len(FREQ))
            if law == "arms":
                arg = np.pi * FREQ * length / C
                mu = -line * slow
                path = (
                    np.exp(-1j * arg * (3 + mu)) * np.sinc(arg * (1 - mu) / np.pi)
                    + np.exp(-1j * arg * (1 + mu)) * np.sinc(arg * (1 + mu) / np.pi)
                ) / 2
            arms.append(np.outer(pair, path))
        out.append((arms[0] - arms[1]) / 2)
    return np.array(out)


def project(z, slow, law):
    if law == "zero":
        a, b = 0.0, 0.0
    elif law == "breathing":
        a, b = net.antenna(SITES[0], SKY)[2] / net.antenna(SITES[1], SKY)[2], 0.0
    elif law in ("vector", "tensor", "arms"):
        h, l, v = response(law, slow)
        denom = l[0] * v[1] - l[1] * v[0]
        if abs(denom).min() < 1.0e-7:
            raise ArithmeticError("singular donor projections")
        a = (h[0] * v[1] - h[1] * v[0]) / denom
        b = (l[0] * h[1] - l[1] * h[0]) / denom
    else:
        raise ValueError(law)
    # Archived products already align the sites for speed c. Anchor every
    # alternate prediction to the same signed Hanford datum and template.
    shift = np.exp(2j * np.pi * FREQ[None, :] * (slow - 1) * DELTA[:, None])
    shift[1] *= -a
    shift[2] *= -b
    return z * shift


def bands(z, n):
    starts = []
    for left, right in ((90, 120), (120, 160), (160, 230)):
        starts.extend(np.linspace(left, right, n, endpoint=False))
    return np.add.reduceat(z, np.searchsorted(FREQ, starts), axis=-1)


def stack(x):
    return np.concatenate([x.real, x.imag], axis=-1)


def distance(e, cov):
    return np.sum(e * np.linalg.solve(cov, e[..., None])[..., 0], axis=-1)


def calibration():
    box = qmc.Sobol(6, scramble=True, seed=16122026).random_base2(10)
    corners = (np.arange(64)[:, None] >> np.arange(6)) & 1
    x = np.vstack((np.zeros((1, 6)), 2 * corners - 1, 2 * box - 1))
    return (1 + x[:, :3] * GAIN) * np.exp(1j * x[:, 3:] * PHASE)


def sensitivity(z, trials, threshold):
    # Apply the same complex factors to all event and background frequencies
    # at each site. Estimation of the original template remains frozen.
    ds = []
    for i in range(0, len(trials), 96):
        out = stack(np.einsum("as,tsj->atj", trials[i : i + 96], z))
        data = out[:, 1:]
        n = data.shape[1]
        avg = data.mean(axis=1)
        dif = data - avg[:, None, :]
        cov = dif.transpose(0, 2, 1) @ dif * ((1 + 1 / n) / (n - 1))
        ds.append(distance(out[:, 0] - avg, cov))
    vals = np.concatenate(ds)
    return dict(
        n=len(vals),
        passed=int((vals <= threshold).sum()),
        range=[float(vals.min()), float(vals.max())],
        nominal=float(vals[0]),
    )


def score(projected, divisions, trials=None):
    z = bands(projected, divisions)
    obs = z[0].sum(axis=0)
    controls = z[1:].sum(axis=1)
    n = len(controls)
    raw = obs - controls.mean(axis=0)
    residual = stack(raw)
    dim = len(residual)
    cov = np.cov(stack(controls).T) * (1 + 1 / n)
    threshold = dim * (n - 1) / (n - dim) * stats.f.ppf(0.95, dim, n - dim)
    inflated = cov.copy()
    for site in range(3):
        for delta in [GAIN[site], 1j * PHASE[site]]:
            err = stack(z[0, site] * delta)
            inflated += np.outer(err, err)
    d2 = float(distance(residual, cov))
    item = dict(
        squared_distance=d2,
        threshold=float(threshold),
        squared_distance_with_calibration=float(distance(residual, inflated)),
        passed=bool(d2 <= threshold),
        observed_minus_forecast_by_band=np.stack(
            [raw.real, raw.imag], axis=-1
        ).tolist(),
        covariance=cov.tolist(),
        condition=float(np.linalg.cond(cov)),
    )
    if trials is not None:
        s = sensitivity(z, trials, threshold)
        if abs(s["nominal"] - d2) > 1e-8:
            raise ArithmeticError("calibration anchor")
        item["sensitivity"] = s
    return item


def forecast(step):
    z = load()
    models = {}
    trials = calibration()
    for i, key in enumerate(MODELS):
        x = project(z, step / 200, key)
        models[key] = {
            str(n): score(x, n, trials if key != "zero" else None) for n in DIVISIONS
        }
        report(i + 1, len(MODELS), "wave responses")
    return dict(step=step, slowness=step / 200, models=models)


def ranges(indices):
    result = []
    for k in indices:
        if result and result[-1][1] + 1 == k:
            result[-1][1] = k
        else:
            result.append([k, k])
    return [[a / 200, b / 200] for a, b in result]


def reduce(packets):
    rows = {}
    for p, f in packets:
        a = f["arrival.json"]
        if a["step"] != p["step"] or a["step"] in rows:
            raise ValueError("speed grid")
        rows[a["step"]] = a["models"]
    if set(rows) != set(STEPS):
        raise ValueError("incomplete")
    out = {}
    for law in MODELS:
        out[law] = {}
        for n in DIVISIONS:
            data = [rows[k][law][str(n)] for k in STEPS]
            row = dict(
                accepted=ranges(k for k, a in enumerate(data) if a["passed"]),
                distances=[a["squared_distance"] for a in data],
                with_linear_calibration=ranges(
                    k
                    for k, a in enumerate(data)
                    if a["squared_distance_with_calibration"] <= a["threshold"]
                ),
            )
            if law != "zero":
                row["sample_any"] = ranges(
                    k for k, a in enumerate(data) if a["sensitivity"]["passed"]
                )
                row["sample_all"] = ranges(
                    k
                    for k, a in enumerate(data)
                    if a["sensitivity"]["n"] == a["sensitivity"]["passed"]
                )
            out[law][str(n)] = row
    return dict(light_speed=rows[200], instantaneous=rows[0], profiles=out)


def main(action, *args):
    if action == "solve":
        evidence("arrival", forecast(int(args[0])))
    elif action == "score":
        records, hashes = parents("transfer-arrival")
        evidence("comparison", dict(reduce(records), inputs=hashes))
    else:
        raise ValueError(action)
    verdict("diagnostic")


if __name__ == "__main__":
    main(*sys.argv[1:])
