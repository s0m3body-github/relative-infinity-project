"""Read Grangier Fig. 4b and forecast its second half from its first half."""

import argparse
import hashlib
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

import numpy as np
from PIL import Image
from scipy.ndimage import find_objects, label
from scipy.optimize import least_squares

from .check_scan import DIGEST
from .study import HERE, save, table


def extract(pdf):
    if hashlib.sha256(pdf.read_bytes()).hexdigest() != DIGEST:
        raise ValueError("Unexpected scan")
    with TemporaryDirectory() as tmp:
        prefix = Path(tmp) / "fringes"
        subprocess.run(
            ["pdfimages", "-f", "6", "-l", "6", "-png", str(pdf), str(prefix)],
            check=True,
        )
        with Image.open(str(prefix) + "-000.png") as im:
            ink = np.asarray(im.crop((270, 697, 1890, 1117)).convert("L")) < 128
    rows = []
    for port, (left, right, bottom, y300) in enumerate(
        ((84, 663, 357, 103), (887, 1464, 356, 103)), 1
    ):
        per_channel = (right - left) / 200
        panel = ink.copy()
        panel[:113] = False
        panel[bottom - 2 :] = False
        panel[:, : left + 21] = False
        panel[:, right + 12 :] = False
        for tick in (50, 100, 150, 200):
            x = round(left + tick * per_channel)
            panel[bottom - 21 :, x - 3 : x + 4] = False
        labels, _ = label(panel, np.ones((3, 3)))
        dots = []
        for idx, box in enumerate(find_objects(labels), 1):
            ys, xs = box
            if xs.stop - xs.start > 6 or ys.stop - ys.start > 8:
                continue
            dy, dx = np.nonzero(labels[box] == idx)
            if len(dy) >= 6 and ys.stop < bottom - 3:
                dots.append(
                    (
                        (xs.start + np.mean(dx) - left) / per_channel,
                        ys.start + np.mean(dy),
                    )
                )
        for start in range(8, 200, 4):
            xs = range(
                round(left + (start - 0.5) * per_channel),
                round(left + (start + 3.5) * per_channel),
            )
            cols = [(x, np.flatnonzero(panel[:, x])) for x in xs]
            samples = [
                ((x - left) / per_channel, np.median(ys)) for x, ys in cols if len(ys)
            ]
            for method, points in (
                ("columns", samples),
                (
                    "resolved_dots",
                    [(ch, y) for ch, y in dots if start - 0.5 <= ch < start + 3.5],
                ),
            ):
                if points:
                    ch, y = np.mean(points, axis=0)
                    rows.append(
                        dict(
                            port=port,
                            method=method,
                            start=start,
                            channel=ch,
                            displayed_counts=300 * (bottom - y) / (bottom - y300),
                            samples=len(points),
                        )
                    )
    return rows


def fit(rows, shape, vary):
    x = np.array([float(r["channel"]) for r in rows])
    y = np.array([float(r["displayed_counts"]) for r in rows])
    port = np.array([int(r["port"]) - 1 for r in rows])
    early = np.array([int(r["start"]) < 100 for r in rows])
    if shape == "flat":
        means = np.array([y[early & (port == p)].mean() for p in (0, 1)])
        return means[port], None

    def predict(v):
        period = v[-1] if vary else 50
        wave = np.cos(2 * np.pi * x / period + v[4])
        if shape == "cubic":
            wave = wave**3
        return np.array(v[:2])[port] + (1 - 2 * port) * np.array(v[2:4])[port] * wave

    lower = [-np.inf, -np.inf, 0, 0, -10]
    upper = [np.inf, np.inf, np.inf, np.inf, 10]
    best = None
    for phi in (-3.0, -1.5, 0.0, 1.5, 3.0):
        result = least_squares(
            lambda v: (predict(v) - y)[early],
            [120, 120, 100, 100, phi] + ([50] if vary else []),
            bounds=(lower + ([46] if vary else []), upper + ([54] if vary else [])),
        )
        if best is None or result.cost < best.cost:
            best = result
    return predict(best.x), best.x[-1] if vary else 50


def analyse(data, out):
    predictions, scores = [], []
    for method in ("columns", "resolved_dots"):
        rows = [r for r in data if r["method"] == method]
        for shape, vary in (
            ("flat", False),
            ("cosine", False),
            ("cubic", False),
            ("cosine", True),
            ("cubic", True),
        ):
            model, period = fit(rows, shape, vary)
            old = len(predictions)
            for r, p in zip(rows, model, strict=True):
                if int(r["start"]) >= 100:
                    predictions.append(
                        dict(
                            **r,
                            shape=shape,
                            early_period_fit=vary,
                            period=period,
                            predicted=p,
                            minus_observed=p - float(r["displayed_counts"])
                        )
                    )
            scored = predictions[old:]
            for port in (1, 2, 0):
                errors = [
                    r["minus_observed"]
                    for r in scored
                    if not port or int(r["port"]) == port
                ]
                scores.append(
                    dict(
                        method=method,
                        shape=shape,
                        early_period_fit=vary,
                        period=period,
                        port=port,
                        n=len(errors),
                        rms=np.sqrt(np.mean(np.square(errors))),
                    )
                )
    save(out / "fringe_predictions.csv", predictions)
    save(out / "fringe_scores.csv", scores)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--scan", type=Path)
    p.add_argument("--out", type=Path, default=Path("build/phase-carrier"))
    arg = p.parse_args()
    arg.out.mkdir(parents=True, exist_ok=True)
    if arg.scan:
        rows = extract(arg.scan)
        save(arg.out / "fringe_bins.csv", rows)
    else:
        rows = table(HERE / "data/fringe_bins.csv")
    analyse(rows, arg.out)
