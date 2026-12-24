"""Detuning sign, matched-frequency pairs and out-of-amplitude predictions, in GHz and rad."""

import csv
from bisect import bisect_left
from collections import defaultdict
from dataclasses import dataclass
from math import copysign, hypot
from pathlib import Path
from statistics import mean

HERE = Path(__file__).parent
DETUNINGS = tuple(k / 1000 for k in range(60, 151, 15))


def virtual_shift(detuning, coupling):
    """Signed bare-connected eigenvalue of the two-state block with eigenvalues near 0 and -Δ."""
    if detuning == 0:
        raise ValueError("At resonance the bare-state branch is ambiguous")
    return copysign(
        2 * coupling**2 / (hypot(detuning, 2 * coupling) + abs(detuning)), detuning
    )


def read_scans():
    scans = defaultdict(lambda: defaultdict(list))
    with (HERE / "data/phase.csv").open() as stream:
        for r in csv.DictReader(stream):
            scans[r["spin"]][float(r["amplitude"])].append(
                (float(r["frequency_GHz"]), float(r["phase_rad"]))
            )
    return {q: {a: sorted(v) for a, v in tracks.items()} for q, tracks in scans.items()}


def partition(scans):
    """Odd-numbered amplitudes train each device. Even-numbered sweeps are withheld in full."""
    amps = sorted(scans)
    return ({a: scans[a] for a in amps[::2]}, {a: scans[a] for a in amps[1::2]})


def interpolate(scan, frequency):
    i = bisect_left(scan, (frequency, -float("inf")))
    if i < len(scan) and scan[i][0] == frequency:
        return scan[i][1]
    if i == 0 or i == len(scan):
        raise ValueError("Detuning extrapolates outside the measured scan")
    (x, y), (v, w) = scan[i - 1 : i + 1]
    if v - x > 0.031:
        raise ValueError(
            "Unmeasured interval exceeds the frequency interpolation guard"
        )
    return y + (w - y) * (frequency - x) / (v - x)


def pair(scan, center, detuning):
    lo = interpolate(scan, center - detuning)
    hi = interpolate(scan, center + detuning)
    return (hi - lo) / 2, (hi + lo) / 2


def line(xs, ys):
    mx, my = mean(xs), mean(ys)
    slope = sum((x - mx) * (y - my) for x, y in zip(xs, ys, strict=True)) / sum(
        (x - mx) ** 2 for x in xs
    )
    return my - slope * mx, slope


def resonance(controls):
    lowest = controls[min(controls)]
    left = min(lowest, key=lambda p: p[1])[0]
    right = max(lowest, key=lambda p: p[1])[0]
    if not 0 < right - left < 0.03:
        raise ValueError("Lowest-power extrema do not bracket a dispersive crossing")
    mid = (right + left) / 2
    near = [
        [(f, p) for f, p in track if abs(f - mid) <= 0.08]
        for track in controls.values()
    ]

    def error(center):
        total = 0
        for track in near:
            xs = [1 / (f - center) for f, p in track]
            ys = [p for f, p in track]
            c, k = line(xs, ys)
            total += sum((c + k * x - y) ** 2 for x, y in zip(xs, ys))
        return total

    # Uniform deterministic grid inside the two measured extrema. Resolution ≈10 kHz.
    return min((left + (right - left) * i / 1000 for i in range(1, 1000)), key=error)


@dataclass(frozen=True)
class Calibration:
    center: float
    gain: float  # rad GHz per squared programmed amplitude
    offset: float  # rad
    even_slope: float  # rad per squared programmed amplitude

    def phase(self, amplitude, delta):
        return self.offset + amplitude**2 * (self.even_slope + self.gain / delta)


def basis(scan, center, d):
    # Apply the same interpolation as the observation to 1/Δ on each side.
    # Only the two donors on each side enter; no virtual value at resonance is needed.
    virtual = [(f, 1 / (f - center)) for f, _ in scan if f != center]
    return pair(virtual, center, d)


def calibrate(controls, center=None):
    if center is None:
        center = resonance(controls)
    xy, even = [], []
    for amp, scan in controls.items():
        for d in DETUNINGS:
            odd, avg = pair(scan, center, d)
            signed_basis, even_basis = basis(scan, center, d)
            xy.append((amp**2 * signed_basis, odd))
            even.append((amp**2, even_basis, avg))
    gain = sum(x * y for x, y in xy) / sum(x * x for x, y in xy)
    offset, slope = line(
        [a for a, _, _ in even], [v - a * b * gain for a, b, v in even]
    )
    return Calibration(center, gain, offset, slope)


def forecasts(q, held, fit, local=True):
    out = []
    for a, track in held.items():
        for d in DETUNINGS:
            obs_odd, obs_even = pair(track, fit.center, d)
            if local:
                # The leading virtual energy is g²/Δ. The gain includes the fixed pulse integral.
                model = [
                    (f, fit.phase(a, f - fit.center))
                    for f, _ in track
                    if f != fit.center
                ]
                odd, even = pair(model, fit.center, d)
            else:
                bo, be = basis(track, fit.center, d)
                odd = a * a * fit.gain * bo
                even = fit.offset + a * a * (fit.even_slope + fit.gain * be)
            out.append(
                {
                    "spin": q,
                    "amplitude": a,
                    "detuning_MHz": round(1000 * d),
                    "odd": odd,
                    "even": even,
                    "observed_odd": obs_odd,
                    "observed_even": obs_even,
                }
            )
    return out
