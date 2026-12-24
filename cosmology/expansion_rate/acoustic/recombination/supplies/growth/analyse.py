"""Pass coupled spectra through the DESI window and the ACT lensing-only likelihood."""

import argparse
import gzip
import json
from itertools import combinations
from pathlib import Path

import numpy as np
from numpy.polynomial.legendre import leggauss, legval
from scipy.interpolate import CubicSpline

from . import conditioning
from .spectra import read_spectrum


def galaxy_file(path):
    import h5py

    with h5py.File(path) as f:
        k = f["window/theory/spectrum/0/k"][:]
        W = f["window/value"][:]
        C = f["covariance/value"][:] / 1e8
        powers = (
            np.concatenate([f[f"observable/spectrum/{ell}/value"][:] for ell in (0, 2)])
            / 1e4
        )
        edges = f["observable/spectrum/0/k_edges"][:]
        centers = f["observable/spectrum/0/k"][:]
    mids = edges.mean(axis=1)
    target = np.flatnonzero(np.tile((mids >= 0.020) & (mids < 0.045), 2))
    train = np.flatnonzero(np.tile((mids >= 0.045) & (mids < 0.120), 2))
    ct = C[np.ix_(train, train)]
    cross = C[np.ix_(target, train)]
    gain = np.linalg.solve(ct, cross.T).T
    conditional = C[np.ix_(target, target)] - gain @ cross.T
    info = {
        "training": powers[train].tolist(),
        "precision": np.linalg.inv(ct).tolist(),
        "cross": gain.tolist(),
        "conditional_cov": conditional.tolist(),
        "observed": powers[target].tolist(),
        "errors": np.sqrt(C.diagonal()[target]).tolist(),
        "raw_target_cov": C[np.ix_(target, target)].tolist(),
        "k": np.tile(centers, 2)[target].tolist(),
        "ell": np.repeat([0, 2], len(centers))[target].tolist(),
    }
    return info, k, W[np.r_[train, target]]


def designs(spec, fid, k, window):
    mu, weight = leggauss(48)
    # k_fid is in h_fid/Mpc. The CLASS spectrum below uses physical Mpc.
    aperp = spec["chi"] / fid["chi"]
    apar = fid["H"] / spec["H"]
    dilation = np.sqrt((1 - mu**2) / aperp**2 + mu**2 / apar**2)
    wav = k[:, None] * fid["h"] * dilation
    u = mu / apar / dilation
    L2 = (3 * u * u - 1) / 2.0
    lnk = np.log(spec["k"])
    power = np.exp(CubicSpline(lnk, np.log(spec["pk"]))(np.log(wav)))
    rate = CubicSpline(lnk, spec["growth"])(np.log(wav))
    vol = fid["h"] ** 3 / (apar * aperp**2)
    slope = (wav / (0.1 * spec["h"])) ** 2
    bases = [
        power * (rate * u * u) ** 2,
        2 * power * rate * u * u,
        power,
        np.ones_like(power) * 1e4,
        slope * power,
        slope * power * L2,
    ]
    output = []
    for form in bases:
        multipoles = [
            form @ (weight * legval(mu, [0] * ell + [1.0]) * ((2 * ell + 1) / 2))
            for ell in (0, 2, 4)
        ]
        output.append((window @ np.concatenate(multipoles) * vol / 1e4).tolist())
    return output


def act_files(folder):
    y = np.loadtxt(folder / "clkk_bandpowers_act.txt")[2:-6] * 1e7
    w = np.loadtxt(folder / "binning_matrix_act.txt")[2:-6]
    cov = np.loadtxt(folder / "covmat_act_cmbmarg.txt")[2:-6, 2:-6] * 1e14
    # ACT DR6 v1.2 uses 796 simulations and the CMB-marginalized covariance.
    hartlap = (796 - len(y) - 2) / (796 - 1)
    used = np.where(np.any(w != 0, axis=0))[0]
    start, end = used[0], used[-1] + 1
    return {
        "observed": y.tolist(),
        "errors": np.sqrt(cov.diagonal()).tolist(),
        "measurement_cov": (cov / hartlap).tolist(),
        "ell": (w @ np.arange(w.shape[1])).tolist(),
        "first_ell": int(start),
        "window": w[:, start:end].tolist(),
        "hartlap": hartlap,
    }


def lens_cl(spec, control, nl, info):
    start = info["first_ell"]
    window = np.asarray(info["window"])
    ls = np.arange(start, start + window.shape[1])

    def at(s):
        if ls[-1] > s["ell"][-1] or ls[0] < s["ell"][0]:
            raise ValueError("The theory must cover every multipole in the window.")
        return np.interp(ls, s["ell"], s["clkk"])

    linear = at(spec) * 1e7
    corrected = linear * at(nl) / at(control)
    return corrected.tolist(), (window @ corrected).tolist(), (window @ linear).tolist()


def squared(x, cov):
    return float(np.dot(x, np.linalg.solve(cov, x)))


def evaluate(idx, work, galaxy, act, output):
    ins, wavenumbers, window = galaxy_file(galaxy)
    lens = act_files(act)
    primary = {}
    report = {}

    def read(key):
        return read_spectrum(work / idx[key])

    fid = read("fiducial")
    all_names = sorted({"/".join(key.split("/")[:2]) for key in idx if "/" in key})
    for name in all_names:
        cosmo, model = name.split("/")
        shifts = {}
        central = None
        for key in sorted(idx):
            root, sep, axis = key.rpartition("/")
            if root != name or not sep:
                continue
            spec = read(key)
            ctrl = read(f"{cosmo}/fixed/{axis}")
            nl = read(f"{cosmo}/fixed/{axis}/nonlinear")
            template = designs(spec, fid, wavenumbers, window)
            fit = conditioning.forecast(ins, template)
            clkk, act_prediction, linear = lens_cl(spec, ctrl, nl, lens)
            if axis == "central":
                central = {
                    "desi": fit,
                    "act": act_prediction,
                    "act_linear": linear,
                    "desi_bias_and_shot": conditioning.forecast(ins, template[:4]),
                    "density": float(spec["field"]),
                    "r_drag_Mpc": float(spec["rdrag"]),
                    "z_visibility": float(spec["zvis"]),
                    "cold_growth_at_003": float(
                        np.interp(0.03, spec["k"], spec["growth"])
                    ),
                }
                if f"{key}/refined" in idx:
                    better = read(f"{key}/refined")
                    _, rv, _ = lens_cl(better, ctrl, nl, lens)
                    gf = conditioning.forecast(
                        ins, designs(better, fid, wavenumbers, window)
                    )
                    central["resolution"] = {
                        "desi_change": (
                            np.array(gf["predicted"]) - fit["predicted"]
                        ).tolist(),
                        "act_change": (np.array(rv) - act_prediction).tolist(),
                    }
                if name in ("high/1e-29-d16", "high/fixed"):
                    primary[name] = {"templates": template, "clkk": clkk}
            else:
                shifts[axis] = {
                    "desi": fit["predicted"],
                    "act": act_prediction,
                    "field": float(spec["field"]),
                    "r_drag_Mpc": float(spec["rdrag"]),
                }
        for detector, pred, cov, obs in (
            (
                "desi",
                central["desi"]["predicted"],
                central["desi"]["measurement_cov"],
                ins["observed"],
            ),
            ("act", central["act"], lens["measurement_cov"], lens["observed"]),
        ):
            ext = np.zeros_like(cov, dtype=float)
            derivatives = {}
            for axis, entry in shifts.items():
                if axis.endswith("+1"):
                    diff = (
                        np.array(entry[detector]) - shifts[axis[:-2] + "-1"][detector]
                    ) / 2
                    derivatives[axis[:-2]] = diff.tolist()
                    ext += np.outer(diff, diff)
            total = cov + ext
            delta = np.array(pred) - obs
            stats = {
                "nominal_chi2": squared(delta, cov),
                "chi2": squared(delta, total),
                "external_cov": ext.tolist(),
                "covariance": total.tolist(),
                "derivatives": derivatives,
            }
            if detector == "act":
                stats["linear_chi2_same_cov"] = squared(
                    np.array(central["act_linear"]) - obs, total
                )
                stats["first_four_chi2"] = squared(delta[:4], total[:4, :4])
                w = np.linalg.solve(total, pred)
                stats["measured_over_predicted_amplitude"] = float(
                    np.dot(w, obs) / np.dot(w, pred)
                )
                stats["amplitude_error"] = float(1 / np.sqrt(np.dot(w, pred)))
                for label, metric in (("conditional", cov), ("propagated", total)):
                    weighted = np.linalg.solve(metric, pred)
                    amplitude = float(weighted @ obs / (weighted @ pred))
                    stats[label + "_shape"] = {
                        "amplitude": amplitude,
                        "amplitude_error": float(1 / np.sqrt(weighted @ pred)),
                        "chi2": squared(amplitude * np.array(pred) - obs, metric),
                    }
            central[detector + "_score"] = stats
            if name in primary:
                primary[name][detector + "_external_cov"] = ext.tolist()
        central["boundary_displacements"] = [
            k for k, s in shifts.items() if s["field"] == 0 and model != "fixed"
        ]
        report[name] = central

    distances = {}
    for cosmo in ("high", "red"):
        for d in (1, 16):
            keys = [f"{cosmo}/1e-{p}-d{d}" for p in (31, 30, 29)]
            group = {}
            for x, y in combinations(keys, 2):
                samples = (report[x], report[y])
                gap_g = np.subtract(*(s["desi"]["predicted"] for s in samples))
                gap_l = np.subtract(*(s["act"] for s in samples))
                # The same training data are used. Compare the two signed forecasts in
                # one fixed measurement metric, before adding any calibration variance.
                first, second = (np.array(s["act"]) for s in samples)
                weight = np.linalg.solve(lens["measurement_cov"], second)
                factor = float(weight @ first / (weight @ second))
                group[x.split("/")[1] + ":" + y.split("/")[1]] = {
                    "desi": squared(gap_g, ins["conditional_cov"]) ** 0.5,
                    "act": squared(gap_l, lens["measurement_cov"]) ** 0.5,
                    "act_shape": squared(
                        first - factor * second, lens["measurement_cov"]
                    )
                    ** 0.5,
                    "second_amplitude": factor,
                }
            distances[f"{cosmo} d={d}"] = group
    status = {
        "observations": {"desi": ins, "act": lens},
        "primary": primary,
        "models": report,
        "period_distances": distances,
    }
    if output.suffix == ".gz":
        content = (
            json.dumps(status, separators=(",", ":"), allow_nan=False) + "\n"
        ).encode()
        output.write_bytes(gzip.compress(content, mtime=0))
    else:
        output.write_text(json.dumps(status, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for n in ("index", "galaxy", "act", "output"):
        parser.add_argument(n, type=Path)
    args = parser.parse_args()
    evaluate(
        json.loads(args.index.read_text()),
        args.index.parent,
        args.galaxy,
        args.act,
        args.output,
    )
