"""Reproduce the linear Weyl potential spectrum and cold-tracer growth from one coupled solve."""

import argparse
import fcntl
import hashlib
import json
import re
from concurrent.futures import ThreadPoolExecutor
from math import sqrt
from pathlib import Path

import numpy as np

from ...evolve import Solver, controls
from ...scalar.dynamics import Background
from .. import oscillator
from ..fit_oscillator import CURVATURES, MASSES, fit

ROOT = Path(__file__).parent
ZEFF = 0.510
CALIBRATIONS = ("galaxy electron", "red-giant electron", "WMAP standard")


def read_spectrum(path):
    with np.load(path) as arrays:
        return dict(arrays)


def columns(file, names):
    with file.open() as stream:
        for line in stream:
            if not line.startswith("#"):
                raise ValueError(f"No column labels in {file}")
            if "1:" in line:
                indices = {
                    label.strip(): int(number) - 1
                    for number, label in re.findall(
                        r"(\d+):(.+?)(?=\s+\d+:|\s*$)", line
                    )
                }
                return np.loadtxt(
                    stream, usecols=[indices[key] for key in names], ndmin=2
                ).T
    raise ValueError(f"Empty CLASS output {file}")


def field_parameters(old_code, work, p, mass, d, previous):
    if previous is None:
        try:
            row = fit((old_code, work / "drag", p, mass, d, 1024, 0.16))
        except ValueError as exc:
            if "different signs" not in str(exc):
                raise
            # At the red-giant boundary an oscillator can only shorten the ruler.
            from ..fit_oscillator import curve

            zero = curve(
                Solver(old_code, work / "drag", threads=1), p, mass, d, 0.0, 1024, 0.16
            )
            if zero["r_drag_Mpc"] >= 100 * p["hrd"] / p["H0"]:
                raise
            return {}, 0.0, 0.0
    else:
        row = previous
    bg = Background(p["H0"], p["omegam"], p["omegabh2"], p["YHe"])
    h0 = bg.hubble * 1000 / oscillator.MPC_M
    m = mass * oscillator.MPC_M / (oscillator.HBAR_EV_S * 299792458.0)
    model = oscillator.Model(
        mass / (oscillator.HBAR_EV_S * h0), d, bg.matter, bg.radiation, bg.electrons
    )
    xi = sqrt(2 * row["initial_excess"] / d)
    hist = oscillator.normalized_history(model, xi)
    norm = 1 + d * hist["final_x"] ** 2 / 2
    field = row["present_field_crit"]
    config = {
        "Omega_electron_field": field,
        "scf_parameters": ",".join(
            f"{v:.17g}" for v in (m, d, bg.electrons / norm, norm, xi, 0)
        ),
        "attractor_ic_scf": "no",
        "varying_fundamental_constants": "instantaneous",
    }
    return config, field, xi


def spectrum(
    engine,
    old_code,
    p,
    mass,
    d,
    previous=None,
    *,
    nonlinear=False,
    refined=False,
    fiducial=False,
):
    field_config, field, xi = (
        ({}, 0.0, 0.0)
        if not mass
        else field_parameters(old_code, engine.work, p, mass, d, previous)
    )
    h = p["H0"] / 100
    # Take the growth derivative of the same tracer at two nearby redshifts.
    step = 0.005 if refined else 0.01
    zs = [ZEFF - step, ZEFF, ZEFF + step]
    cdm = (p["omegam"] - field) * h * h - p["omegabh2"]
    config = {
        "H0": p["H0"],
        "omega_b": p["omegabh2"],
        "omega_cdm": cdm,
        "N_ur": 3.046,
        "T_cmb": 2.7255,
        "YHe": p["YHe"],
        "tau_reio": p["tau"],
        "n_s": p["ns002"],
        "k_pivot": 0.002,
        "A_s": p["a002"] * 1e-9,
        "recombination": "HyRec",
        "compute damping scale": "yes",
        "thermodynamics_verbose": 1,
        "background_verbose": 1,
        "output": "mTk,mPk,lCl",
        "z_pk": ",".join(f"{z:.6f}" for z in zs),
        "l_max_scalars": 1150 if refined else 1000,
        "write background": "yes",
        "P_k_max_1/Mpc": 4 if nonlinear else 1.8,
        "tight_coupling_approximation": 2,
        "k_per_decade_for_pk": 64 if refined else 40,
        "k_per_decade_for_bao": 110 if refined else 80,
        "background_evolver": 2,
        "tol_background_integration": 2e-10 if refined else 1e-9,
        "background_Nloga": 80000 if refined else 40000,
        "tol_perturbations_integration": 5e-6 if refined else 3e-5,
        "evolver": 2,
        "overwrite_root": "yes",
        **field_config,
    }
    if refined:
        config.update(
            perturbations_sampling_stepsize=0.04,
            k_step_sub=0.025,
            l_linstep=15,
            tight_coupling_trigger_tau_c_over_tau_h=0.007,
            tight_coupling_trigger_tau_c_over_tau_k=0.005,
        )
    if nonlinear:
        config["non linear"] = "halofit"
    if fiducial:
        config.update(
            H0=67.36,
            omega_b=0.02237,
            omega_cdm=0.1200,
            N_ur=2.0328,
            N_ncdm=1,
            m_ncdm=0.06,
            T_ncdm=0.71611,
        )
    tag = hashlib.sha256(
        (engine.version + json.dumps(config, sort_keys=True)).encode()
    ).hexdigest()[:20]
    folder = engine.work / tag
    folder.mkdir(parents=True, exist_ok=True)
    # Identical primordial/control sets can recur in a covariance scan.
    with (folder / "run.lock").open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        cached = folder / "predicted.npz"
        if cached.exists():
            return cached
        epochs, _ = engine.execute(config, folder)
        bg = folder / "out_background.dat"
        names = ["z", "H [1/Mpc]", "comov. dist.", "(.)rho_b", "(.)rho_cdm"]
        z, H, chi, rhob, rhoc = columns(bg, names)[:, ::-1]
        at = lambda v: float(np.interp(ZEFF, z, v))
        fraction = at(rhob) / (at(rhob) + at(rhoc))
        if field:
            rhof, rhocrit = columns(bg, ["(.)rho_scf", "(.)rho_crit"])
            actual_field = rhof[-1] / rhocrit[-1]
        else:
            actual_field = 0.0
        curves = []
        for i in range(1, 4):
            k, db, dc = columns(
                folder / f"out_z{i}_tk.dat", ["k (h/Mpc)", "d_b", "d_cdm"]
            )
            curves.append(fraction * db + (1 - fraction) * dc)
        kh = k * config["H0"] / 100
        pk = (
            2
            * np.pi**2
            / kh**3
            * config["A_s"]
            * (kh / 0.002) ** (config["n_s"] - 1)
            * curves[1] ** 2
        )
        growth = (np.log(abs(curves[0])) - np.log(abs(curves[2]))) / (
            np.log1p(zs[2]) - np.log1p(zs[0])
        )
        ell, dl = np.loadtxt(folder / "out_cl.dat", unpack=True)
        # CLASS writes L(L+1)C_phi/(2 pi). Convergence has two angular derivatives.
        kk = dl * np.pi * ell * (ell + 1) / 2.0
        pending = folder / "predicted.pending.npz"
        np.savez_compressed(
            pending,
            k=kh,
            pk=pk,
            growth=growth,
            clkk=kk,
            ell=ell,
            H=at(H),
            chi=at(chi),
            frac_b=fraction,
            field=actual_field,
            field_input=field,
            xi=xi,
            h=config["H0"] / 100,
            rdrag=epochs["sound_drag_Mpc"],
            zvis=epochs["z_visibility"],
        )
        pending.replace(cached)
        return cached


def jobs(scans):
    archive = json.loads((ROOT.parent / "oscillator-results.json").read_text())
    for label, cosmo in zip(("high", "red", "wmap"), CALIBRATIONS, strict=True):
        names, mean, cov = controls(cosmo)
        variants = {"central": mean}
        if scans:
            for name, offset in zip(names, np.linalg.cholesky(cov).T, strict=True):
                for sign in (-1, 1):
                    variants[f"{name}{sign:+d}"] = mean + sign * offset
        for how, values in variants.items():
            p = dict(zip(names, map(float, values), strict=True))
            models = [(0, 0)]
            if label != "wmap":
                models.extend((m, d) for m in MASSES for d in CURVATURES)
            for mass, d in models:
                descriptor = "fixed" if not mass else f"{mass:.0e}-d{d}"
                prev = (
                    archive[f"{mass:.0e} d={d}"]["central"]
                    if mass and label == "high" and how == "central"
                    else None
                )
                base = f"{label}/{descriptor}/{how}"
                yield base, p, mass, d, prev, {}
                if not mass:
                    yield base + "/nonlinear", p, mass, d, prev, {"nonlinear": True}
                if how == "central" and (
                    not mass or (mass, d) == (1e-29, 16) or (mass, d) == (1e-29, 1)
                ):
                    yield base + "/refined", p, mass, d, prev, {"refined": True}
            if how == "central" and label == "wmap":
                yield "fiducial", p, 0, 0, None, {"fiducial": True}


def generate(binary, old_code, work, workers, threads, scans):
    engine = Solver(binary, work, threads=threads)

    def run(job):
        name, p, m, d, prev, kw = job
        return name, str(
            spectrum(engine, old_code, p, m, d, prev, **kw).relative_to(engine.work)
        )

    with ThreadPoolExecutor(max_workers=workers) as pool:
        return dict(pool.map(run, jobs(scans)))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binary", type=Path)
    parser.add_argument("background_binary", type=Path)
    parser.add_argument("work", type=Path)
    parser.add_argument("--workers", type=int, default=5)
    parser.add_argument("--threads", type=int, default=3)
    parser.add_argument("--scans", action="store_true")
    args = parser.parse_args()
    index = generate(
        args.binary,
        args.background_binary,
        args.work,
        args.workers,
        args.threads,
        args.scans,
    )
    (args.work / ("scan-index.json" if args.scans else "index.json")).write_text(
        json.dumps(index, indent=2) + "\n"
    )
