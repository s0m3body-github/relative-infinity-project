"""Rebuild drag, visibility, sound and diffusion from ionization and the finite collision moments."""

import argparse
import json
from math import pi, sqrt
from pathlib import Path

import numpy as np
from scipy.integrate import cumulative_trapezoid

from .collision import shear

# CLASS v3.4.4 atomic and temperature conventions, SI units.
C = 299792458.0
MPC = 3.085677581282e22
G = 6.67428e-11
MH = 1.673575e-27
SIGMA = 6.6524616e-29
KB = 1.3806504e-23
PLANCK = 6.62606896e-34


def reconstruct(folder, stride=1, *, angular_coefficient=None):
    params = dict(
        line.strip().split(" = ", 1)
        for line in (folder / "input.ini").read_text().splitlines()
    )
    rate, matter, baryon, helium, q, cmb = [
        float(params[name])
        for name in ("H0", "Omega_m", "omega_b", "YHe", "varying_me", "T_cmb")
    ]
    raw = np.loadtxt(folder / "out_thermodynamics.dat", usecols=(1, 3))
    # Keep both ends even on a coarsened grid. Only z and x_e enter from HyRec.
    z, xe = raw[np.unique(np.r_[np.arange(0, len(raw), stride), len(raw) - 1])].T
    a = 1 / (1 + z)
    crit = 3 * (rate * 1000 / MPC) ** 2 / (8 * pi * G)
    photon = (8 * pi**5 * (KB * cmb) ** 4 / (15 * PLANCK**3 * C**5)) / crit
    radiation = photon * (1 + 7 / 8 * (4 / 11) ** (4 / 3) * float(params["N_ur"]))
    omega_b = baryon / (rate / 100) ** 2
    loading = 0.75 * omega_b * a / photon
    alpha = float(params["varying_alpha"])
    sigma = (
        SIGMA
        * np.where(z >= float(params["varying_transition_redshift"]), alpha / q, 1.0)
        ** 2
    )
    opacity = crit * omega_b * (1 - helium) / MH * xe * sigma * MPC / a**2
    # Integrate in scale factor. The incoming conformal time uses matter plus radiation.
    distance_unit = C / (rate * 1000)
    d_eta_da = distance_unit / np.sqrt(
        radiation + matter * a + (1 - radiation - matter) * a**4
    )
    eta_ini = (
        distance_unit * 2 * a[-1] / (sqrt(radiation + matter * a[-1]) + sqrt(radiation))
    )
    eta = eta_ini + cumulative_trapezoid(d_eta_da[::-1], a[::-1], initial=0)[::-1]
    optical = cumulative_trapezoid(opacity, -eta, initial=0)
    drag_depth = cumulative_trapezoid(opacity / loading, -eta, initial=0)
    z_drag = np.interp(1, drag_depth, z)
    log_visibility = np.log(opacity) - optical
    index = np.argmax(log_visibility)
    local = slice(index - 1, index + 2)
    quad, linear, _ = np.polyfit(z[local] - z[index], log_visibility[local], 2)
    z_rec = z[index] - linear / (2 * quad)
    speed = 1 / np.sqrt(3 * (1 + loading))
    tail_lo, tail_hi = eta_ini * speed[-1], eta_ini / sqrt(3)
    sound = (tail_lo + tail_hi) / 2 + cumulative_trapezoid(
        speed[::-1], eta[::-1], initial=0
    )[::-1]
    coefficient = (
        float(shear()["shear_coefficient"])
        if angular_coefficient is None
        else angular_coefficient
    )
    diffusion = (loading**2 + coefficient * (1 + loading)) / (
        6 * opacity * (1 + loading) ** 2
    )
    initial_variance = coefficient * eta_ini / (18 * opacity[-1])
    variance = (
        initial_variance
        + cumulative_trapezoid(diffusion[::-1], eta[::-1], initial=0)[::-1]
    )
    sound_rec = np.interp(z_rec, z, sound)
    inverse_k = sqrt(np.interp(z_rec, z, variance))
    return {
        "z_visibility": float(z_rec),
        "z_drag": float(z_drag),
        "sound_visibility_Mpc": float(sound_rec),
        "sound_drag_Mpc": float(np.interp(z_drag, z, sound)),
        "damping_wavelength_Mpc": 2 * pi * inverse_k,
        "inverse_kD_Mpc": inverse_k,
        "diffusion_to_sound": inverse_k / sound_rec,
        "theta100": 100 * sound_rec / (eta[0] - np.interp(z_rec, z, eta)),
        "incoming_sound_half_width_Mpc": (tail_hi - tail_lo) / 2,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "folder",
        type=Path,
        help="a central solver run containing the thermodynamics table",
    )
    args = parser.parse_args()
    print(json.dumps({s: reconstruct(args.folder, s) for s in (1, 2, 4, 8)}, indent=2))
