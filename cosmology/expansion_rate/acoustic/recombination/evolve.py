"""Reproduce the lensed EE templates from the external controls with CLASS and HyRec."""

import argparse
import fcntl
import hashlib
import json
import os
import re
import subprocess
from concurrent.futures import ThreadPoolExecutor
from itertools import repeat
from pathlib import Path

import numpy as np
from scipy.linalg import block_diag
from scipy.optimize import brentq

from .records import BINS, HERE
from .reservoir import release

MODELS = (
    "galaxy electron",
    "ordinary electron",
    "WMAP standard",
    "red-giant electron",
    "alpha rival",
    "alpha matched angle",
)
PARAMETERS = ("H0", "omegam", "hrd", "omegabh2", "ns002", "a002", "tau", "YHe")


def controls(model):
    wmap = json.loads((HERE / "wmap9.json").read_text())
    mean, cov = np.array(wmap["mean"]), np.array(wmap["covariance"])
    helium, helium_se = 0.2453, 0.0034
    if model == "WMAP standard":
        names = [name for name in PARAMETERS if name != "hrd"]
        return names, np.r_[mean, helium], block_diag(cov, helium_se**2)
    if model == "red-giant electron":
        hubble, error = 70.39, np.linalg.norm([1.22, 1.33, 0.70])
    else:
        hubble, error = 73.50, 0.81
    # DESI-only flat fit, Eq. 17. h*r_drag and Omega_m share a strong anticorrelation.
    desi_se = np.array([0.0086, 0.73])
    desi_cov = np.outer(desi_se, desi_se) * [[1.0, -0.92], [-0.92, 1.0]]
    values = np.r_[hubble, 0.2975, 101.54, mean[2:], helium]
    return PARAMETERS, values, block_diag(error**2, desi_cov, cov[2:, 2:], helium_se**2)


SCALARS = {
    "z_visibility": "maximum of visibility function\\) at z",
    "sound_visibility_Mpc": "with comoving sound horizon",
    "theta100": "sound horizon angle 100\\*theta_s",
    "damping_wavelength_Mpc": "comoving photon damping scale",
    "z_optical_depth_one": "Thomson optical depth crosses one at z_\\*",
    "z_drag": "baryon drag stops at z",
    "sound_drag_Mpc": "with comoving sound horizon rs",
}


class Solver:
    def __init__(self, binary, work, threads=2):
        self.binary = str(binary.resolve())
        self.version = hashlib.sha256(binary.read_bytes()).hexdigest()
        self.work = work.resolve()
        self.threads = threads
        self.windows = np.loadtxt(HERE / "spt" / "EE_lxl_window_functions.txt.gz")

    def run(self, p, q, *, sky=False, history=False, precision=False, extra=None):
        config = {
            "H0": p["H0"],
            "Omega_m": p["omegam"],
            "omega_b": p["omegabh2"],
            "n_s": p["ns002"],
            "k_pivot": 0.002,
            "A_s": p["a002"] * 1e-9,
            "tau_reio": p["tau"],
            "YHe": p["YHe"],
            "T_cmb": 2.7255,
            "N_ur": 3.046,
            "varying_fundamental_constants": "instantaneous",
            "varying_transition_redshift": 50,
            "varying_alpha": 1,
            "varying_me": q,
            "recombination": "HyRec",
            "compute damping scale": "yes",
            "thermodynamics_verbose": 1,
            "overwrite_root": "yes",
        }
        if sky:
            config.update(
                output="tCl,pCl,lCl",
                lensing="yes",
                non_linear="hmcode",
                hmcode_version="2020",
                l_max_scalars=4100,
                delta_l_max=1000,
                accurate_lensing=1,
                format="camb",
            )
        if precision:
            config.update(
                l_max_scalars=4600,
                delta_l_max=1400,
                l_linstep=15,
                perturbations_sampling_stepsize=0.06,
                k_step_sub=0.03,
            )
        if history:
            config["write thermodynamics"] = "yes"
        config.update(extra or {})
        key = hashlib.sha256(
            (self.version + json.dumps(config, sort_keys=True)).encode()
        ).hexdigest()[:20]
        folder = self.work / key
        folder.mkdir(parents=True, exist_ok=True)
        with (folder / "run.lock").open("a") as lock:
            fcntl.flock(lock, fcntl.LOCK_EX)
            return self.execute(config, folder)

    def execute(self, config, folder):
        summary = folder / "summary.json"
        if summary.exists():
            return json.loads(summary.read_text()), folder
        params = folder / "input.ini"
        params.write_text(
            "".join(f"{key} = {value}\n" for key, value in config.items())
            + f"root = {folder / 'out'}\n"
        )
        run = subprocess.run(
            [self.binary, str(params)],
            cwd=folder,
            capture_output=True,
            check=False,
            text=True,
            env={**os.environ, "OMP_NUM_THREADS": str(self.threads)},
        )
        (folder / "solver.log").write_text(run.stdout + run.stderr)
        if run.returncode:
            raise RuntimeError(
                f"CLASS failed in {folder}: {(run.stdout + run.stderr)[-900:]}"
            )
        values = {
            name: float(re.search(pattern + r" = ([0-9.eE+\-]+)", run.stdout).group(1))
            for name, pattern in SCALARS.items()
        }
        tmp = folder / "summary.tmp"
        tmp.write_text(json.dumps(values))
        tmp.replace(summary)
        return values, folder

    def model(
        self, model, names, values, *, history=False, precision=False, extra=None
    ):
        p = dict(zip(names, map(float, values), strict=True))
        alpha_law = model in ("alpha rival", "alpha matched angle")

        def run_ratio(ratio, **settings):
            options = dict(extra or {})
            if alpha_law:
                options["varying_alpha"] = ratio
                if settings.get("sky"):
                    options.setdefault("l_max_scalars", 4500)
            return self.run(p, 1.0 if alpha_law else ratio, extra=options, **settings)

        if model in ("galaxy electron", "red-giant electron") or alpha_law:
            target = 100 * p["hrd"] / p["H0"]

            def error(q):
                vals, _ = run_ratio(q)
                return vals["sound_drag_Mpc"] - target

            q = brentq(error, 0.85, 1.2, xtol=2e-8)
        else:
            q = 1.0
        vals, folder = run_ratio(q, sky=True, history=history, precision=precision)
        ell, ee = np.loadtxt(folder / "out_cl_lensed.dat", usecols=(0, 2), unpack=True)
        ls = self.windows[:, 0]
        if not np.array_equal(ls, ell[: len(ls)]):
            raise ValueError(
                "The multipoles in the windows and CLASS output must coincide."
            )
        angle_ratio = 1.0
        if model == "alpha matched angle":
            mass, _ = self.model(
                "galaxy electron", names, values, precision=precision, extra=extra
            )
            angle_ratio = mass["theta100"] / vals["theta100"]
        if ls[-1] * angle_ratio > ell[-1]:
            raise ValueError(
                "Increase the computed multipole range before angular matching."
            )
        ee = np.interp(ls * angle_ratio, ell, ee)
        # candl common.AberrationCorrection, evaluated in C_ell before returning to D_ell.
        ee = ee + 0.0004826 * ls**2 * (ls + 1) * np.gradient(ee / (ls * (ls + 1)))
        bins = self.windows[:, 1:].T @ ee
        energy = release(
            str(1.0 if alpha_law else q), str(p["omegabh2"]), str(p["YHe"])
        )
        return {
            **vals,
            **{k: float(v) for k, v in energy.items()},
            "q": 1.0 if alpha_law else q,
            "alpha_ratio": q if alpha_law else 1.0,
            "angular_dilation": angle_ratio,
            "bins": bins[list(BINS)].tolist(),
        }, folder


def generate(binary, work, output, workers, threads):
    engine = Solver(binary, work, threads)
    result = {}
    with ThreadPoolExecutor(max_workers=workers) as pool:
        for model in MODELS:
            names, mean, cov = controls(model)
            central, folder = engine.model(model, names, mean, history=True)
            cholesky = np.linalg.cholesky(cov)
            # h*r_drag drops out of the ordinary-electron solver.
            directions = [
                col
                for i, col in enumerate(cholesky.T)
                if not (model == "ordinary electron" and names[i] == "hrd")
            ]
            points = [mean + sign * col for col in directions for sign in (-1, 1)]

            varied = [
                curve
                for curve, _ in pool.map(
                    engine.model, repeat(model), repeat(names), points
                )
            ]
            pairs = list(zip(varied[::2], varied[1::2], strict=True))
            errors = {
                key: float(np.linalg.norm([(b[key] - a[key]) / 2 for a, b in pairs]))
                for key in (
                    *SCALARS,
                    "q",
                    "alpha_ratio",
                    "keV_per_electron",
                    "keV_per_nucleon",
                    "delta_rho_over_photons",
                    "y_if_all",
                )
            }
            result[model] = {
                "central": central,
                "input_errors": errors,
                "variations": [[a["bins"], b["bins"]] for a, b in pairs],
            }
            print(
                f"{model}: q={central['q']:.6f}, r_drag={central['sound_drag_Mpc']:.4f}, {folder}",
                flush=True,
            )
    output.write_text(json.dumps(result, separators=(",", ":"), allow_nan=False) + "\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binary", type=Path)
    parser.add_argument("work", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--workers", type=int, default=3)
    parser.add_argument("--threads", type=int, default=2)
    args = parser.parse_args()
    generate(args.binary, args.work, args.output, args.workers, args.threads)
