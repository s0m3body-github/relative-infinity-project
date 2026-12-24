"""Frequencies of the three measured shapes of each molten drop, with shared calibration."""

import csv
from fractions import Fraction as F
from functools import lru_cache
from math import pi, sqrt
from .extract_tables import DATA
from .surface import finite_stiffness

SOURCE = "https://www.nature.com/articles/s41526-023-00254-7/tables/1"


def rows(filename):
    with (DATA / filename).open(newline="") as stream:
        return list(csv.DictReader(stream))


def bands(sample, steps=1, accuracy=0):
    """Intervals for f²/[l(l-1)(l+2)], using the actual frequency scan steps."""
    out = []
    for l in (2, 3, 4):
        f, step = sample[f"f{l}"], sample[f"step{l}"]
        width = steps * step + accuracy * f
        stiffness = l * finite_stiffness(l, 4, F(1, 8))
        out.append(
            (max(F(0), f - width) ** 2 / stiffness, (f + width) ** 2 / stiffness)
        )
    return out


def sample_feasible(sample, steps=1, accuracy=0):
    allowed = bands(sample, steps, accuracy)
    return max(a for a, b in allowed) <= min(b for a, b in allowed)


@lru_cache
def experiment():
    samples = []
    for row in rows("drop_modes.csv"):
        sample = {
            k: (F(v) if k not in ("sample", "material") else v) for k, v in row.items()
        }
        for l in (3, 4):
            a = sample["f2"] * sqrt(l * finite_stiffness(l, 4, F(1, 8)) / 8)
            sample[f"prediction{l}"] = a
            sample[f"reference{l}"] = sample["f2"] * sqrt(l * (l - 1) * (l + 2) / 8)
        f2, f3 = sample["f2"], sample["f3"]
        smax = 1 - F(8, 30) * ((f3 - sample["step3"]) / (f2 + sample["step2"])) ** 2
        sample["upper_mean_eta_scan"] = None if smax < 0 else min(1, 4 * smax)
        sample["at_scan_steps"] = sample_feasible(sample)
        sample["with_1pct"] = sample_feasible(sample, 1, F(1, 100))
        sample["with_5pct"] = sample_feasible(sample, 1, F(5, 100))
        sample["surface_tension_from_f2_N_m"] = (
            3 * pi * float(sample["mass_mg"]) * 1e-6 * float(f2**2) / 8
        )
        samples.append(sample)
    # Every positive hemisphere-contact distribution obeys f4 <= 3 f2.
    minimax = max(
        max(0, (s["f4"] - 3 * s["f2"]) / (s["step4"] + 3 * s["step2"])) for s in samples
    )
    if not all(sample_feasible(s, minimax) for s in samples):
        raise ArithmeticError("The pairwise bound no longer certifies the optimum")
    tin = [(s, bands(s)) for s in samples if s["material"] == "Tin"]

    def material_overlap(selected):
        intervals = [
            (s["mass_mg"] * v[i][0], s["mass_mg"] * v[i][1])
            for s, v in tin
            for i in selected
        ]
        # M f²/F in mg Hz². Use 3π*1e-6 to convert to surface tension in N/m.
        return [
            float(f) * 3 * pi * 1e-6
            for f in (max(a for a, b in intervals), min(b for a, b in intervals))
        ]

    return dict(
        samples=samples,
        minimax_steps=minimax,
        shared_tin_f2=material_overlap([0]),
        shared_tin_all=material_overlap([0, 1, 2]),
    )


def report():
    from simulator.evidence import Reading, Score, paired_report

    r = experiment()
    obs = []
    h = []
    ref = []
    for s in r["samples"]:
        for l in (3, 4):
            # Reported widths are sweep precision. They are retained as such in metrics, not observation SEs.
            obs.append(
                Reading(f"{s['material']} {s['sample']}, degree {l}", float(s[f"f{l}"]))
            )
            h.append(s[f"prediction{l}"])
            ref.append(s[f"reference{l}"])
    good = sum(s["at_scan_steps"] for s in r["samples"])

    def score(p):
        return Score(
            p,
            good == len(r["samples"]),
            dict(
                samples_pass_scan=good,
                samples=len(r["samples"]),
                optimal_scan_multiplier=float(r["minimax_steps"]),
                samples_pass_with_5pct=sum(s["with_5pct"] for s in r["samples"]),
            ),
        )

    result = paired_report(
        "molten-drop-shape-modes",
        SOURCE,
        "For each specimen one scale must accommodate both reserved peaks and its degree-two calibration within the printed scan steps. Precision criterion.",
        "Classical Rayleigh free-drop modes",
        "Hz",
        obs,
        score(h),
        score(ref),
        family="Capillary dynamics",
    )
    for point, (s, l) in zip(
        result["comparison"]["points"],
        ((s, l) for s in r["samples"] for l in (3, 4)),
        strict=True,
    ):
        point["scan_step_hz"] = float(s[f"step{l}"])
        point["calibration_hz"] = float(s["f2"])
        point["calibration_scan_step_hz"] = float(s["step2"])
    return result
