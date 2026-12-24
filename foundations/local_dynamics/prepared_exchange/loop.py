"""Propagate the actual two-link launch and phase recipes before resolving energy."""

import argparse
from pathlib import Path
from math import pi, sqrt, cos, sin, acos
from fractions import Fraction as Q
import numpy as np
from scipy.linalg import expm
from simulator.energy_path import propagate
from simulator.local import rotation
from foundations.local_dynamics.phase_carrier.study import table, save
from .cavity import EX, HERE


def recipe(turns, offset, sign=True):
    a = 2 * pi * (turns + offset) / 3
    return np.exp(1j * a * np.arange(3)) * [1, -1 if offset and sign else 1, 1]


def launch(g, duration):
    # Path order is Q2, Q1, Q3. Read the result in device order.
    state = propagate(([0, 1, 0], [0, 0, 0]), Q(str(g)) / 1000, duration, bits=48)
    return np.array(
        [
            complex(
                Q(state.real[j], state.denominator), Q(state.imag[j], state.denominator)
            )
            for j in (1, 0, 2)
        ]
    )


def seed_bounds(seed_rows, tag, allowance):
    # PSD of the real part gives a Gram representation for the sign-unwound seed.
    r = {
        (int(a["row"]), int(a["col"])): float(a["real"])
        for a in seed_rows
        if a["seed"] == tag
    }

    def coherence(i, j):
        vals = [r[k] for k in ((i, j), (j, i)) if k in r]
        return abs(np.mean(vals))

    if tag == "W":
        c = sum(coherence(i, j) for i, j in ((1, 2), (2, 4), (1, 4)))
        return c - 3 * allowance, min(1, c + 3 * allowance)
    c12, c14 = coherence(1, 2), coherence(1, 4)
    # ||v2-v4|| <= ||v2-v1||+||v1-v4||. Each entry has a graphic allowance.
    spread = sum(
        sqrt(max(0, r[i, i] + r[1, 1] - 2 * c + 4 * allowance))
        for i, c in ((2, c12), (4, c14))
    )
    lower24 = (r[2, 2] + r[4, 4] - 2 * allowance - spread**2) / 2
    upper24 = sqrt((r[2, 2] + allowance) * (r[4, 4] + allowance))
    return c12 + c14 - 2 * allowance + lower24, min(
        1, c12 + c14 + 2 * allowance + upper24
    )


def analyse(out):
    seed = table(HERE / "data/seed_readings.csv")
    w = [r for r in seed if r["seed"] == "W"]
    p1 = float(next(r["real"] for r in w if r["row"] == r["col"] == "4"))
    coherence = sum(float(r["real"]) for r in w if r["row"] != r["col"]) / 2
    corrected = np.array([1, 1j, 1j])
    ideal = np.ones(3) / sqrt(3)
    star = np.array([[0, 1, 1], [1, 0, 0], [1, 0, 0]])
    area_g = acos(sqrt(p1)) * 1000 / (40 * 2 * pi * sqrt(2))
    launches = [
        ("nominal 4 MHz", 4, corrected),
        ("half-strength", 2, corrected),
        ("raw pulse no fixed phase", 4, np.ones(3)),
        ("one seed population", area_g, corrected),
    ]
    rows = []
    states = []
    for model, g, correction in launches:
        v = launch(g, 40) * correction
        states.append(
            dict(
                launch=model,
                g_MHz=g,
                Q1=abs(v[0]) ** 2,
                Q2=abs(v[1]) ** 2,
                Q3=abs(v[2]) ** 2,
                ideal_seed_overlap=abs(np.vdot(ideal, v)) ** 2,
                best_energy_magnitude=2
                * (abs(v[0] * v[1]) + abs(v[1] * v[2]) + abs(v[2] * v[0])),
            )
        )
    readings = table(EX / "shared_phase/results/energy_predictions.csv")
    for r in readings:
        name = r["branch"]
        q = Q(r["flux_turns"])
        u = float(q)
        phi = 2 * pi * u
        offset = {"black": 0, "orange": 0.5, "olive": -0.5}[name]
        m = {0: 0, 0.5: -1, -0.5: 1}[offset]
        c = float(rotation((q + m) / 3, 36)[0])
        h = np.array([[0, 1, np.exp(-1j * phi)], [1, 0, 1], [np.exp(1j * phi), 1, 0]])
        obs = float(r["observed"])
        for model, g, correction in launches + [
            ("ideal seed", None, None),
            ("omit W-like sign", None, None),
        ]:
            if g is None:
                v = ideal.astype(complex)
                ref = v
            else:
                v = launch(g, 40) * correction
                ref = (
                    expm(-2j * pi * g * 0.040 * star) @ np.array([1, 0, 0])
                ) * correction
            actual_z = recipe(u, offset, sign=model != "omit W-like sign")
            state = actual_z * v
            ref = actual_z * ref
            # Back to uniform gauge, then project on translation eigenvectors.
            amps = np.fft.fft(state * np.exp(-1j * phi * np.arange(3) / 3)) / sqrt(3)
            weights = abs(amps) ** 2
            mean = sum(
                2 * float(rotation((q + k) / 3, 36)[0]) * weights[k] for k in range(3)
            )
            standard = float(np.vdot(ref, h @ ref).real)
            rows.append(
                dict(
                    branch=name,
                    turns=u,
                    model=model,
                    observed=obs,
                    prediction=mean,
                    standard=standard,
                    minus_observed=mean - obs,
                    standard_minus_observed=standard - obs,
                    minus_standard=mean - standard,
                    selected_weight=weights[m % 3],
                    w0=weights[0],
                    w_plus=weights[1],
                    w_minus=weights[2],
                )
            )
        val = 2 * c * coherence
        # Real W seed transported to W-like using its documented sign change.
        # Im parts unknown; quote PSD envelopes separately.
        rows.append(
            dict(
                branch=name,
                turns=u,
                model="W real seed transferred",
                observed=obs,
                prediction=val,
                standard=2 * cos((phi + 2 * pi * m) / 3) * coherence,
                minus_observed=val - obs,
                standard_minus_observed=2 * cos((phi + 2 * pi * m) / 3) * coherence
                - obs,
                minus_standard=val - 2 * cos((phi + 2 * pi * m) / 3) * coherence,
                selected_weight="",
                w0="",
                w_plus="",
                w_minus="",
            )
        )
    save(out / "launches.csv", states)
    save(out / "branch_predictions.csv", rows)
    scores = []
    for model in dict.fromkeys(r["model"] for r in rows):
        z = [r for r in rows if r["model"] == model]
        for branch in ("all", "black", "orange", "olive"):
            a = [r for r in z if branch == "all" or r["branch"] == branch]
            scores.append(
                dict(
                    model=model,
                    branch=branch,
                    rms=np.sqrt(np.mean([r["minus_observed"] ** 2 for r in a])),
                    max_standard_difference=max(abs(r["minus_standard"]) for r in a),
                )
            )
    save(out / "branch_scores.csv", scores)
    bands = []
    for allowance in (0.01, 0.02, 0.03):
        for r in readings:
            name = r["branch"]
            u = float(r["flux_turns"])
            m = {"black": 0, "olive": 1, "orange": -1}[name]
            tag = "W" if name == "black" else "W-like"
            lo, hi = seed_bounds(seed, tag, allowance)
            a = 2 * pi * (u + m) / 3
            lower = min(
                2 * (c * cos(a) - (1 - c) * abs(sin(a)) / sqrt(3)) for c in (lo, hi)
            )
            upper = max(
                2 * (c * cos(a) + (1 - c) * abs(sin(a)) / sqrt(3)) for c in (lo, hi)
            )
            bands.append(
                dict(
                    branch=name,
                    turns=u,
                    graphic_allowance=allowance,
                    coherence_low=lo,
                    coherence_high=hi,
                    lo=lower,
                    hi=upper,
                    observed=r["observed"],
                    in_band=lower <= float(r["observed"]) <= upper,
                )
            )
    save(out / "seed_envelopes.csv", bands)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, default=Path("build/prepared-exchange"))
    out = p.parse_args().out
    out.mkdir(parents=True, exist_ok=True)
    analyse(out)
