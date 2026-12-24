"""Fit the five independently acquired heating spectra and check the publisher's axis order."""

import argparse
import csv
import hashlib
import json
from pathlib import Path

import numpy as np
from scipy.optimize import least_squares
from scipy.stats import spearmanr

from .phase import HERE


def fit_spectra():
    with (HERE / "data/preheat.csv").open() as stream:
        vals = np.array(
            [
                [float(r[key]) for key in ("time_us", "frequency_GHz", "probability")]
                for r in csv.DictReader(stream)
            ]
        )
    results = []
    for t in np.unique(vals[:, 0]):
        f, prob = vals[vals[:, 0] == t, 1:].T
        mhz = 1000 * (f - 16.47)
        r = {"time_us": t}
        for name in ("gaussian", "lorentzian"):

            def errors(x, mhz=mhz, prob=prob, name=name):
                base, h, c, w = x
                d = (mhz - c) / w
                shape = np.exp(-0.5 * d * d) if name == "gaussian" else 1 / (1 + d * d)
                return base + h * shape - prob

            x = least_squares(
                errors,
                [np.median(prob), 0.4, mhz[np.argmax(prob)], 0.15],
                bounds=([0, 0, min(mhz), 0.01], [1, 1, max(mhz), 2]),
            ).x
            center = 16470 + x[2]
            r[name] = {
                "workbook_MHz": center,
                "figure_order_MHz": 1000 * (min(f) + max(f)) - center,
                "probability_rms": float(np.sqrt(np.mean(errors(x) ** 2))),
            }
        results.append(r)
    return results, vals


def audit_figure(path, vals):
    from PIL import Image

    digest = hashlib.sha256(path.read_bytes()).hexdigest()
    if digest != "afb9fcb7468767227ba1383ba37d4cdc868bf170672a331f4ccc85071bc03a50":
        raise ValueError(
            "Expected the publisher's native-resolution Extended Data Fig. 7 JPEG"
        )
    image = np.array(Image.open(path).convert("RGB")).astype(float)
    if image.shape != (888, 1049, 3):
        raise ValueError("Use the native-resolution Extended Data Fig. 7 JPEG")
    # Centers of the 40 columns and the five labeled rows on the publication's axes.
    # Mask green curve pixels and use the median luminance of the central 9 × 9 patch.
    pixels = []
    for y in [780, 682, 583, 485, 387]:
        for x in np.round(103.5 + 19.89 * np.arange(40)).astype(int):
            patch = image[y - 4 : y + 5, x - 4 : x + 5].reshape(-1, 3)
            keep = patch[:, 1] < patch[:, 0]
            pixels.append(
                np.median(patch[keep] @ [0.2126, 0.7152, 0.0722])
                if keep.any()
                else np.nan
            )
    p = vals[:, 2].reshape(5, 40)
    pixels = np.array(pixels)
    ok = np.isfinite(pixels)
    return {
        "usable_pixels": int(ok.sum()),
        "file_sha256": digest,
        "rank_correlation_read_columns_left_to_right": spearmanr(
            pixels[ok], p.ravel()[ok]
        ).statistic,
        "rank_correlation_follow_frequency_headings": spearmanr(
            pixels[ok], p[:, ::-1].ravel()[ok]
        ).statistic,
    }


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--figure", type=Path)
    args = p.parse_args()
    fits, values = fit_spectra()
    result = {"line_centers": fits}
    if args.figure:
        result["frequency_axis_audit"] = audit_figure(args.figure, values)
    print(json.dumps(result, indent=2))
