"""Forecast negative-side fluorescence from positive-side settings at the same angle."""

import argparse
import csv
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
TARGET = np.arange(2862.5, 2867, 0.5)
CENTRES = np.arange(2867, 2871.25, 0.25)


def at(signal, freq):
    """Linear interpolation on the 0.5 MHz instrument grid, including exact hits."""
    f = (np.asarray(freq) - 2860) * 2
    if np.any((f < 0) | (f > 39)):
        raise ValueError("Frequency outside the archived grid")
    left, right = np.floor(f).astype(int), np.ceil(f).astype(int)
    return (
        signal[:, left, :] * (1 - (f - left))[..., None]
        + signal[:, right, :] * (f - left)[..., None]
    )


def rms(residual):
    return float(np.sqrt(np.mean(residual**2)))


def best_centre(train, shape=False):
    target = at(train, TARGET)

    def loss(c):
        residual = at(train, 2 * c - TARGET) - target
        if shape:
            residual = residual - residual.mean(axis=-1, keepdims=True)
        return rms(residual)

    return min(CENTRES, key=loss)


def prediction(signal, c, targets, law):
    if law == "mirror":
        return at(signal, 2 * c - targets)
    centre = at(signal, c)[:, None, :]
    if law == "invariant":
        return np.broadcast_to(centre, (len(signal), len(targets), signal.shape[-1]))
    if law == "mean_positive":
        return np.broadcast_to(
            at(signal, 2 * c - targets).mean(axis=1, keepdims=True),
            (len(signal), len(targets), signal.shape[-1]),
        )
    if law == "quadratic":
        # Least-squares slope against offset squared, fixed centre intercept.
        slope = (
            (at(signal, c + 1) - centre[:, 0]) + 4 * (at(signal, c + 2) - centre[:, 0])
        ) / 17
        return centre + (targets - c)[None, :, None] ** 2 * slope[:, None, :]
    raise ValueError(law)


def write_csv(path, rows):
    with path.open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=rows[0])
        writer.writeheader()
        writer.writerows(rows)


def run(out):
    out.mkdir(exist_ok=True, parents=True)
    with np.load(HERE / "chevrons.npz") as data:
        angles, t, z = data["angle"], data["pulse_ns"], data["signal"]
    early = (t >= 130) & (t <= 1990)
    train = z[::2, :, :][:, :, early]
    c = best_centre(train)
    jack = [best_centre(np.delete(train, i, axis=0)) for i in range(len(train))]
    print("training centre", c, "delete-one range", min(jack), max(jack))
    rows = []
    for window, mask in [
        ("early", early),
        ("with_first", t <= 1990),
        ("late", t > 1990),
        ("full", t >= 100),
    ]:
        held = z[1::2, :, :][:, :, mask]
        for tag, center in [
            ("paper_slice", 2868.0),
            ("nominal", 2870.0),
            ("trained", c),
            ("shape_trained", best_centre(train, shape=True)),
        ]:
            for region, targets in [
                ("outer", TARGET),
                ("near", 2868 - np.arange(0.5, 2.1, 0.5)),
            ]:
                if region == "near" and tag != "paper_slice":
                    continue
                target = at(held, targets)
                for law in ["invariant", "mirror", "mean_positive", "quadratic"]:
                    pred = prediction(held, center, targets, law)
                    for a, e in zip(angles[1::2], pred - target):
                        rows.append(
                            {
                                "window": window,
                                "centre": tag,
                                "mhz": center,
                                "region": region,
                                "law": law,
                                "angle_deg": a,
                                "rms": rms(e),
                                "bias": float(e.mean()),
                                "shape_rms": rms(e - e.mean(axis=-1, keepdims=True)),
                            }
                        )
    write_csv(out / "angle_scores.csv", rows)
    for tag in ["paper_slice", "nominal", "trained", "shape_trained"]:
        for region in ["near", "outer"]:
            if tag != "paper_slice" and region == "near":
                continue
            print(
                tag,
                region,
                {
                    law: round(
                        rms(
                            np.array(
                                [
                                    r["rms"]
                                    for r in rows
                                    if (r["window"], r["centre"], r["region"], r["law"])
                                    == ("early", tag, region, law)
                                ]
                            )
                        ),
                        1,
                    )
                    for law in ["invariant", "mirror", "mean_positive", "quadratic"]
                    if tag == "paper_slice" or region == "outer"
                },
            )
    return c


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=Path("build/diamond-detuning"))
    run(parser.parse_args().out)
