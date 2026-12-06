"""Electron-impact excitation and elastic/inelastic ratios from one finite Coulomb target."""

import csv
from collections import defaultdict
from functools import cache
from math import cos, fsum, hypot, radians, sin, sqrt
from pathlib import Path

from .hydrogen import density_squares

HERE = Path(__file__).resolve().parent
HARTREE_EV = 27.211386245981
THRESHOLD_EV = 10.2
SOURCES = (
    "https://doi.org/10.1088/0022-3700/8/10/016",
    "https://doi.org/10.1088/0022-3700/20/17/031",
    "https://doi.org/10.1103/PhysRevA.41.5916",
)


@cache
def columns(spacing=0.2, extent=18, half=False, folder=HERE / "results"):
    profile = defaultdict(list)
    with (folder / "atomic_columns.csv").open(newline="") as fp:
        for r in csv.DictReader(fp):
            if (
                float(r["spacing_a"]),
                float(r["extent_a"]),
                r["shift_x"] == "True",
            ) == (spacing, extent, half):
                profile[r["observable"]].append(
                    (float(r["coordinate_a"]), float(r["weight"]))
                )
    if not all(profile[k] for k in ("charge_2s_y", "charge_2p_y", "charge_elastic_y")):
        raise ValueError("Missing selected Coulomb target.")
    return profile


def cross_sections(energy_ev, angle_deg, profile):
    ki = sqrt(2 * energy_ev / HARTREE_EV)
    kf = sqrt(2 * (energy_ev - THRESHOLD_EV) / HARTREE_EV)
    sine = sin(radians(angle_deg) / 2)
    q = hypot(ki - kf, 2 * sqrt(ki * kf) * sine)
    qe = 2 * ki * sine
    norm = 4 * (kf / ki) / q**4

    def transform(kind, trig, momentum):
        return fsum(w * trig(momentum * x) for x, w in profile[kind])

    inelastic = norm * (
        transform("charge_2s_y", cos, q) ** 2 + transform("charge_2p_y", sin, q) ** 2
    )
    continuum = norm * float(sum(density_squares(str(q))))
    elastic = 4 / qe**4 * (1 - transform("charge_elastic_y", cos, qe)) ** 2
    elastic_continuum = 4 / qe**4 * (1 - 1 / (1 + (qe / 2) ** 2) ** 2) ** 2
    return q, inelastic, continuum, elastic / inelastic, elastic_continuum / continuum


def records(ratio=False, spacing=0.2, extent=18, half=False, folder=HERE / "results"):
    filename = "impact_ratios.csv" if ratio else "impact_angles.csv"
    profile = columns(spacing, extent, half, folder)
    with (HERE / "data" / filename).open(newline="") as fp:
        for raw in csv.DictReader(fp):
            energy, angle = int(raw["energy_eV"]), int(raw["angle_deg"])
            q, inelastic, continuum, div, div_cont = cross_sections(
                energy, angle, profile
            )
            obs, sigma, cco = (float(raw[key]) for key in ("observed", "quoted", "cco"))
            finite, born = (div, div_cont) if ratio else (inelastic, continuum)
            yield {
                "energy_eV": energy,
                "angle_deg": angle,
                "q_a0": q,
                "observed": obs,
                "quoted": sigma,
                "hajduch": finite,
                "continuum_born": born,
                "cco": cco,
                "hajduch_minus_observed": finite - obs,
                "cco_minus_observed": cco - obs,
                "hajduch_minus_cco": finite - cco,
                "continuum_born_minus_observed": born - obs,
            }
