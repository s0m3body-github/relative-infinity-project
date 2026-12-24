"""Field-free beam survival from counted photons, beam settings and two fixed widths."""

import csv
from collections import defaultdict
from fractions import Fraction as F
from functools import cache
from math import ceil, isqrt, log
from pathlib import Path
from statistics import linear_regression

from foundations.finite_math.relative_infinity_exponential import exp_interval
from foundations.finite_math.relative_infinity_toolkit_v02 import log_interval
from gravity.spherical_collapse.exterior.interval import I
from simulator.comparison import Reading, Score, paired_report

from .. import hydrogen

HERE = Path(__file__).parent
SOURCE = "https://scholarworks.montana.edu/server/api/core/bitstreams/1688fed3-372b-4ed8-b97f-9037237da4dd/content"
CM_PER_INCH = F("2.54")
C_CM_NS = hydrogen.atom.C * F(1, 10**7)
# Use the lighter proton rest mass for the conservative maximum proper speed.
PROTON_KEV = (
    hydrogen.atom.ME
    * hydrogen.atom.MP_OVER_ME
    * hydrogen.atom.C**2
    / F("1.602176634e-16")
)
# cm/ns from Table 17. These are fitted laboratory speeds, separate from the free decay.
VELOCITY = {"T18": F(".4230"), "T19": F(".4588"), "T22": F(".4321"), "T23": F(".4715")}
SETTING_KEV = {"T18": 85, "T19": 100, "T22": 90, "T23": 105}
TOL = F(1, 10**15)
TIME_CELL_NS = F(1, 1000)


def count_interval(n, t=8):
    """Integer outer inversion of two Poisson Chernoff tails, each <= exp(-t)."""
    if not isinstance(n, int) or n < 0 or not isinstance(t, int) or t < 1:
        raise ValueError("Counts must be nonnegative and t a positive integer.")

    def ceil_sqrt(value):
        root = isqrt(value)
        return root + (root * root < value)

    return max(0, n - ceil_sqrt(2 * n * t)), n + t + ceil_sqrt(t * t + 2 * n * t)


def endpoint_ratio(points):
    positions = defaultdict(list)
    for z, count, background in points:
        positions[z].append((count, background))
    if len(positions) < 2:
        raise ValueError("Two distinct positions are needed.")

    def net(z):
        records = positions[z]
        on, off = map(sum, zip(*records, strict=True))
        on_low, on_high = count_interval(on)
        off_low, off_high = count_interval(off)
        return [
            F(v, len(records)) for v in (on - off, on_low - off_high, on_high - off_low)
        ]

    near, far = net(min(positions)), net(max(positions))
    if min(near[1], far[1]) <= 0:
        raise ValueError(
            "The net endpoint counts are unresolved at the stated confidence."
        )
    return far[0] / near[0], far[1] / near[2], far[2] / near[1]


def proper_speed(energy_keV):
    e = F(energy_keV) / PROTON_KEV
    if e <= 0:
        raise ValueError("The kinetic energy must be positive.")
    return I(e * (2 + e)).sqrt() * C_CM_NS


def required_energy(distance_cm, tau_ns, ratio):
    if not (0 < ratio < 1) or min(distance_cm, tau_ns) <= 0:
        raise ValueError(
            "Use a positive distance and lifetime and a survival strictly between zero and one."
        )
    ln = log_interval(ratio, TOL)
    beta_gamma = -I(distance_cm) / (I(ln["low"], ln["high"]) * tau_ns * C_CM_NS)
    squared = beta_gamma * beta_gamma
    return PROTON_KEV * squared / (1 + (1 + squared).sqrt())


def lab_speed(u):
    return u / (1 + (u / C_CM_NS) * (u / C_CM_NS)).sqrt()


@cache
def survival_limit(distance_cm, tau_ns, energy_keV):
    exponent = -I(distance_cm) / (proper_speed(energy_keV) * tau_ns)
    # Dyadic range reduction keeps the finite exponential bounds inexpensive.
    halves = 0
    while exponent.low < -1:
        exponent = exponent / 2
        halves += 1
    _, lo, _ = exp_interval(exponent.low, TOL / 2**halves)
    _, _, hi = exp_interval(exponent.high, TOL / 2**halves)
    bound = I(lo, hi)
    for _ in range(halves):
        bound = bound * bound
    return bound


@cache
def scan_results(link_field=False):
    groups = defaultdict(list)
    for path in (HERE.parent / "data/kelley_t18.csv", HERE / "scans.csv"):
        with path.open(newline="") as stream:
            for r in csv.DictReader(stream):
                groups[r.get("run", "T18"), r["set"]].append(
                    (F(r["z_inches"]), int(r["total"]), int(r["background"]))
                )
    widths = next(hydrogen.width_records())
    extra, standard = widths["doubled_ns"], widths["length_ns"]
    if link_field:
        from ..plaquette import dipole

        emitter = dipole(1)
    results = []
    for (run, name), points in groups.items():
        z, net = zip(*[(z, on - off) for z, on, off in points], strict=True)
        distance = (max(z) - min(z)) * CM_PER_INCH
        ratio, lo, hi = endpoint_ratio(points)
        v = VELOCITY[run]
        u = I(v) / I(1 - (v / C_CM_NS) ** 2).sqrt()
        log_lo, log_hi = log_interval(lo, TOL), log_interval(hi, TOL)
        h = -I(distance) / (u * extra)
        s = -I(distance) / (u * standard)
        setting_u = proper_speed(SETTING_KEV[run])
        h_at_setting = -I(distance) / (setting_u * extra)
        s_at_setting = -I(distance) / (setting_u * standard)

        extra_ok, reference_ok, extra_setting_ok, reference_setting_ok = (
            log_lo["high"] <= p.low and p.high <= log_hi["low"]
            for p in (h, s, h_at_setting, s_at_setting)
        )

        cap = survival_limit(distance, extra, 130)
        speed_factor = -I(distance) / standard
        fitted = linear_regression(
            [float(x * CM_PER_INCH) for x in z], [log(n) for n in net]
        )
        results.append(
            {
                "run": run,
                "set": name,
                "positions": len(points),
                "delta_cm": float(distance),
                "survival": float(ratio),
                "lower": float(lo),
                "upper": float(hi),
                "log_survival": log(float(ratio)),
                "extra_log": float(h.low),
                "reference_log": float(s.low),
                "extra_inside": extra_ok,
                "reference_inside": reference_ok,
                "extra_log_at_setting": float(h_at_setting.low),
                "reference_log_at_setting": float(s_at_setting.low),
                "extra_inside_at_setting": extra_setting_ok,
                "reference_inside_at_setting": reference_setting_ok,
                "reference_speed_low_cm_ns": float(
                    lab_speed(speed_factor / log_lo["high"]).high
                ),
                "reference_speed_high_cm_ns": float(
                    lab_speed(speed_factor / log_hi["low"]).low
                ),
                "cap_130": float(cap.high),
                "cap_260": float(survival_limit(distance, extra, 260).high),
                "minimum_extra_keV": float(required_energy(distance, extra, lo).low),
                "gain_needed_130": float(lo / cap.high),
                "maximum_spacing_fraction_130": float(
                    (-I(log_lo["low"]) * proper_speed(130) * extra / distance).high
                ),
                "maximum_extra_rate_ratio_130": float(
                    (
                        -I(log_lo["low"])
                        * proper_speed(130)
                        * widths["ordinary_ns"]
                        / distance
                        - 1
                    ).high
                ),
                "fit_per_cm": -fitted.slope,
            }
        )
        if link_field:
            row = results[-1]
            row["beat_speed_cm_per_ns"] = float(v)
            row["nominal_energy_keV"] = SETTING_KEV[run]
            for suffix, speed in (("", u), ("_at_setting", setting_u)):
                flight = I(distance) / speed
                at_cell = -flight / emitter.at_spacing_ns
                refined = -flight / emitter.lifetime_ns
                # With x = proper step / lifetime, the rational survival update
                # 1/(1+x) adds at most x*x/2 to log survival relative to exp(-x).
                # Summing covers every partition with proper steps <= TIME_CELL_NS.
                log_excess = -refined.low * TIME_CELL_NS / (2 * emitter.lifetime_ns.low)
                finite = I(refined.low, refined.high + log_excess)
                centre = float((at_cell.low + at_cell.high) / 2)
                row["plaquette_log" + suffix] = centre
                row["plaquette_log_bounds" + suffix] = [float(refined.low), float(refined.high)]
                row["time_steps" + suffix] = ceil(flight.high / TIME_CELL_NS)
                row["time_log_bounds" + suffix] = [float(finite.low), float(finite.high)]
                row["plaquette_inside" + suffix] = log_lo["high"] <= finite.low and finite.high <= log_hi["low"]
                row["plaquette_minus_observed" + suffix] = centre - row["log_survival"]
                row["reference_minus_observed" + suffix] = row["reference_log" + suffix] - row["log_survival"]
    return results


def report(link_field=False):
    rows = [r for r in scan_results(link_field) if r["run"] != "T18"]
    observations = [Reading(r["run"] + " " + r["set"], r["log_survival"]) for r in rows]

    def score(key, inside):
        count = sum(r[inside] for r in rows)
        return Score(
            [r[key] for r in rows],
            count == len(rows),
            {"inside_simultaneous_intervals": count, "scans": len(rows)},
        )

    result = paired_report(
        "hydrogen-plaquette-beam" if link_field else "hydrogen-beam-survival",
        SOURCE + "#page=79",
        "At the beam velocities from the quantum beats, each predicted log survival lies in the simultaneous on/off counting intervals for the 15 scans in Tables 3–5.",
        "Ordinary hydrogen electric-dipole length form at the same measured beam speeds",
        "ln(far/near photon signal)",
        observations,
        score("plaquette_log", "plaquette_inside") if link_field else score("extra_log", "extra_inside"),
        score("reference_log", "reference_inside"),
        family="Atomic radiation",
    )
    result["beam_controls"] = rows
    return result


if __name__ == "__main__":
    import sys

    rows = scan_results()
    writer = csv.DictWriter(sys.stdout, rows[0], lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
