"""Retrospective prediction of two frequency records and a gravitational velocity transfer."""

import argparse
from collections import defaultdict
import cmath
import csv
import math
from pathlib import Path
from statistics import fmean

import numpy as np


HERE = Path(__file__).resolve().parent


def read(name):
    with (HERE / name).open(newline="") as stream:
        return list(csv.DictReader(stream))


def rms(values):
    return math.sqrt(fmean(x * x for x in values))


def signed_record(records, key, observed, predicted):
    records.append((*key, observed, predicted, predicted - observed))


def membrane(records):
    values = defaultdict(list)
    for r in read("membrane.csv"):
        values[(int(r["bias_V"]), r["channel"])].append(float(r["shift"]))
    rows = []
    for v in range(-20, 21):
        mech, cavity = values[v, "mechanical_Hz"], values[v, "cavity_MHz"]
        if mech and cavity:
            rows.append((v, fmean(mech), fmean(cavity)))
    v, m, y = np.array(rows).T
    print(
        f"Membrane: {len(rows)} paired voltage means; missing:",
        sorted(set(range(-20, 21)) - set(v)),
    )
    # Plot baseline corresponds approximately to the unsoftened resonance.
    loss = 1 - (1 + m / 1660) ** 2
    model = loss / (2 + loss)
    designs = {
        "plate": np.column_stack((np.ones_like(v), model)),
        "mechanical_linear": np.column_stack((np.ones_like(v), m)),
        "voltage_squared": np.column_stack((np.ones_like(v), v * v)),
        "voltage_quadratic": np.column_stack((np.ones_like(v), v, v * v)),
        "constant": np.ones((len(v), 1)),
    }
    for polarity in (-1, 1):
        train, test = polarity * v > 0, polarity * v < 0
        for name, X in designs.items():
            coeff = np.linalg.lstsq(X[train], y[train], rcond=None)[0]
            pred = X[test] @ coeff
            print(
                f"  train {polarity:+}, {name}: n={sum(test)}, RMS {rms(pred-y[test]):.4f} MHz"
                f", mean signed residual {fmean(pred-y[test]):+.4f} MHz"
                + (f", G*d={-coeff[1]:.3f} MHz" if name == "plate" else "")
            )
            for bias, obs, est in zip(v[test], y[test], pred):
                signed_record(
                    records,
                    ("membrane", f"train_{polarity:+}", name, int(bias), "MHz"),
                    obs,
                    est,
                )
    edge = [int(np.flatnonzero(v == bias)[0]) for bias in (-20, 0, 20)]
    for i in edge:
        print("  plotted means V/Hz/MHz", rows[i])
    minus, zero, plus = edge
    for label, curve in (("plate displacement", model), ("cavity shift", y)):
        ratio = (curve[plus] - curve[zero]) / (curve[minus] - curve[zero])
        print(f"  endpoint ratio {label}: {ratio:.5f}")


def beams(records):
    rows = read("beams.csv")

    def observed(r):
        return cmath.rect(float(r["ratio_ppb"]), math.radians(float(r["phase_deg"])))

    close = [r for r in rows if float(r["distance_mm"]) == 59]
    test = [r for r in rows if r not in close]
    for calibration in (close, close[:3]):
        z0 = sum(map(observed, calibration)) / len(calibration)
        amplitude = fmean(float(r["ratio_ppb"]) for r in calibration)
        print(f"Beams: {len(calibration)} calibration runs, {len(test)} held-out runs")
        for name in (
            "line",
            "point",
            "fixed_phase",
            "in_phase_offset",
            "published_apparatus",
        ):
            dr, dp = [], []
            for r in test:
                scale = 59 / float(r["distance_mm"])
                if name == "in_phase_offset":
                    z = complex(z0.real, z0.imag * scale**2)
                elif name == "fixed_phase":
                    z = z0 * scale**2
                elif name == "published_apparatus":
                    z = -1j * float(r["apparatus_ratio_ppb"])
                else:
                    z = -1j * amplitude * scale ** (3 if name == "point" else 2)
                magnitude, phase = abs(z), math.degrees(cmath.phase(z))
                obs_amp, obs_phase = float(r["ratio_ppb"]), float(r["phase_deg"])
                dr.append(magnitude - obs_amp)
                dp.append(phase - obs_phase)
                key = ("beam", f"near_{len(calibration)}", name, r["run"])
                signed_record(records, (*key, "ppb"), obs_amp, magnitude)
                signed_record(records, (*key, "deg"), obs_phase, phase)
            print(
                f"  {name}: amplitude RMS {rms(dr):.4f} ppb, phase RMS {rms(dp):.3f} deg"
                f", biases {fmean(dr):+.4f} ppb and {fmean(dp):+.3f} deg"
            )
        print(f"  nearest complex response {z0:.4f} ppb")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--output", type=Path, help="write signed pointwise predictions to this CSV"
    )
    args = parser.parse_args()
    records = []
    membrane(records)
    beams(records)
    if args.output:
        args.output.parent.mkdir(parents=True, exist_ok=True)
        with args.output.open("w", newline="") as stream:
            writer = csv.writer(stream, lineterminator="\n")
            writer.writerow(
                (
                    "campaign",
                    "calibration",
                    "model",
                    "setting",
                    "unit",
                    "observed",
                    "predicted",
                    "residual",
                )
            )
            writer.writerows(records)
