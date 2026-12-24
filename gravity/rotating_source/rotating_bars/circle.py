"""Complex source phase from a measured mechanical resonance circle and an off-tone."""

from cmath import phase, rect
from math import asin, degrees, radians, sqrt
from pathlib import Path
from statistics import mean

from simulator.comparison import rows

from .field import angle
from .workbook import sheet_rows

DATA = Path(__file__).resolve().parent / "data"


def recover(values, background):
    """Fit Re[conj(C)*(z-B)]=|z-B|^2, which is independent of the detunings."""
    v = [z - background for z in values]
    xx = sum(z.real**2 for z in v)
    yy = sum(z.imag**2 for z in v)
    xy = sum(z.real * z.imag for z in v)
    bx = sum(z.real * abs(z) ** 2 for z in v)
    by = sum(z.imag * abs(z) ** 2 for z in v)
    determinant = xx * yy - xy**2
    if determinant <= 1e-14 * xx * yy:
        raise ValueError("At least two independent detuning quadratures are needed")
    return complex((yy * bx - xy * by) / determinant, (xx * by - xy * bx) / determinant)


def raw_reversal():
    data = rows(DATA / "sweeps.csv")
    fits = []
    for p in rows(DATA / "shaft_controls.csv"):
        scan = [r for r in data if r["scan"] == p["scan"]]
        freq = [float(r["Hz"]) for r in scan]
        velocity = [
            rect(1e9 * float(r["velocity_m_s"]), float(r["phase_rad"])) for r in scan
        ]
        (far,) = [i for i, f in enumerate(freq) if f > 44]
        b = velocity[far]
        z = [v for i, v in enumerate(velocity) if i != far]
        c = recover(z, b)
        angle = degrees(phase(c))
        bp = rect(1e9 * float(p["background_m_s"]), float(p["background_phase_rad"]))
        mixed = recover(z, bp)
        omitted = [
            degrees(phase(recover(z[:i] + z[i + 1 :], b))) for i in range(len(z))
        ]
        fits.append(
            {
                "scan": p["scan"],
                "sweep_Hz": freq,
                "background_Hz": freq[far],
                "background_nm_s": abs(b),
                "recovered_nm_s": abs(c),
                "recovered_degrees": angle,
                "with_published_background_degrees": degrees(phase(mixed)),
                "published_degrees": degrees(float(p["published_phase_rad"])),
                "max_omit_one_change_deg": max(abs(x - angle) for x in omitted),
                "radial_rms_nm_s": sqrt(
                    mean((abs(v - b - c / 2) - abs(c) / 2) ** 2 for v in z)
                ),
                "max_reported_shaft_jitter_deg": max(
                    float(p[f"bar{k}_jitter_deg"]) for k in (1, 2)
                ),
            }
        )

    def closure(key):
        a, b, ref = [r[key] for r in fits]
        return a + b - 2 * ref

    return {
        "runs": fits,
        "measured_sum_minus_twice_reference_deg": closure("recovered_degrees"),
        "with_published_background_deg": closure("with_published_background_degrees"),
        "authors_fit_deg": closure("published_degrees"),
    }


def minimum_gain(ratios, closure_degrees):
    """Minimum common gain consistent with a reversal, allowing arbitrary chamber phases."""
    if (
        len(ratios) != 3
        or min(ratios) < 0
        or max(ratios) <= 0
        or not 0 <= closure_degrees < 90
    ):
        raise ValueError(
            "Use three nonnegative chamber/beam ratios and a subquadrant residual"
        )
    target = radians(closure_degrees)
    low, high = 0.0, 1 / max(ratios)
    for _ in range(60):
        gain = (low + high) / 2
        allowed = sum(
            weight * asin(min(1.0, gain * ratio))
            for weight, ratio in zip((1, 1, 2), ratios)
        )
        if allowed < target:
            low = gain
        else:
            high = gain
    return (low + high) / 2


def chamber_bounds(raw=None):
    """Single-channel necessary gains at the response tone, conditional on its measured amplitudes."""
    if raw is None:
        raw = raw_reversal()
    chambers = {v["A"]: v for h, v in sheet_rows("Source_Data_SuppFig1.xlsx") if h == 2}
    channels = {
        "detector_y": ("C", "D"),
        "detector_z": ("E", "F"),
        "transmitter_y": ("G", "H"),
    }
    runs = []
    for run in raw["runs"]:
        day, month, year = run["scan"].split("_")
        chamber = chambers[f"{day}-{month}-{year}"]
        runs.append(
            {
                "scan": run["scan"],
                "beam_nm_s": run["recovered_nm_s"],
                "chamber_nm_s": {
                    name: 1e9 * chamber[value] for name, (value, sd) in channels.items()
                },
                "chamber_sd_nm_s": {
                    name: 1e9 * chamber[sd] for name, (value, sd) in channels.items()
                },
            }
        )
    predicted_closure = -2 * angle(0.30027, 2, "CW-CW")
    residual = abs(raw["measured_sum_minus_twice_reference_deg"] - predicted_closure)

    def gains(multiple):
        return {
            ch: minimum_gain(
                [
                    (r["chamber_nm_s"][ch] + multiple * r["chamber_sd_nm_s"][ch])
                    / r["beam_nm_s"]
                    for r in runs
                ],
                residual,
            )
            for ch in channels
        }

    return {
        "runs": runs,
        "phase_mismatch_deg": residual,
        "minimum_velocity_gain": gains(0),
        "minimum_gain_at_chamber_mean_plus_two_reported_sd": gains(2),
    }


if __name__ == "__main__":
    import json

    print(json.dumps(raw_reversal(), indent=2))
