"""Recover experimental marks from Gu and Zhong, supplementary Fig. S10e–h."""

import argparse
import hashlib
import json
from fractions import Fraction as Q
from io import BytesIO
from pathlib import Path
from statistics import median
from zipfile import ZipFile

import numpy as np
from PIL import Image

DOCX_HASH = "3a9645425b69a06907fff1aeb2c8531a9a769dd7aa71012ef988295f8af39d3c"
EMISSION_HASH = "23dd443917db7c86d0e29e3bcc4da0b48d46b6848de31550b631821ff56f38ac"
JOURNAL_HASH = "d1eb1be59874cc61a8b7ec0a4e46e75545c796700417ab50061f4461070590fa"
MEMBER = "word/media/image10.tiff"


def column_rows(mask, columns, top, bottom):
    rows = {}
    for x in columns:
        ys = np.flatnonzero(mask[top : bottom + 1, x])
        if len(ys):
            low, high = top + int(ys[0]), top + int(ys[-1])
            rows[x] = (low, Q(low + high, 2), high)
    return rows


def center(rows):
    return median(v[1] for v in rows.values())


def rise_time(rows, cold, hot, seconds_per_pixel):
    """20% to 80% of each curve's own temperature rise, independent of trigger zero."""
    crossings = []
    for fraction in (Q(1, 5), Q(4, 5)):
        level = cold + (hot - cold) * fraction
        crossings.append(next(x for x, val in sorted(rows.items()) if val[1] <= level))
    return (crossings[1] - crossings[0]) * seconds_per_pixel


def recover(path):
    data = path.read_bytes()
    if hashlib.sha256(data).hexdigest() != DOCX_HASH:
        raise ValueError(
            "This extraction uses the published 1903 by 841 pixel Fig. S10."
        )
    with ZipFile(BytesIO(data)) as archive:
        rgb = np.asarray(
            Image.open(BytesIO(archive.read(MEMBER))).convert("RGB")
        ).astype(int)
    black = rgb.max(axis=2) < 90
    red = (rgb[:, :, 0] > 170) & (rgb[:, :, 1] < 110) & (rgb[:, :, 2] < 120)

    # S10f. Black electrical markers crossed by a red fit. Tick centres are in native pixels.
    markers = [(597, 732), (650, 686), (719, 632), (804, 568), (879, 500)]
    rises, powers = [], []
    for x, y in markers:
        ys, xs = np.where(black[y - 8 : y + 9, x - 8 : x + 9])
        cx = x - 8 + Q(int(xs.min() + xs.max()), 2)
        cy = y - 8 + Q(int(ys.min() + ys.max()), 2)
        rises.append(2 + (cx - Q("545.5")) * 12 / Q("369.5"))
        powers.append(Q("0.05") - (cy - Q("462.5")) * Q("0.04") / 279)

    # S10g. 1050 and 1500 nm ticks at 1047.5 and 1303. The 980 nm column is 1008.
    # Read each curve against its own coloured axis. Include adjacent columns in the span.
    spectral = {}
    for name, mask, axis_value, axis_pixel, units_per_pixel in (
        ("reflectance_pct", black, 10, 722, Q(8, 264)),
        ("transmittance_pct", red, Q("2.5"), 718, Q("1.5") / 223),
    ):
        rows = column_rows(mask, range(1006, 1011), 500, 680)
        y = rows[1008][1]
        low = min(v[0] for v in rows.values()) - 1
        high = max(v[2] for v in rows.values()) + 1
        spectral[name] = [
            axis_value + (axis_pixel - yy) * units_per_pixel for yy in (high, y, low)
        ]

    # S10h. Local baseline 1–10 s and steady level 190–240 s; avoid legend and camera inset.
    cold = column_rows(black, range(1539, 1550), 700, 750)
    hot = column_rows(black, range(1755, 1813), 510, 620)
    laser_K_per_pixel = Q(9) / Q("244.5")
    rise = (center(cold) - center(hot)) * laser_K_per_pixel
    stroke_range = (
        (min(v[0] for v in cold.values()) - max(v[2] for v in hot.values()) - 2)
        * laser_K_per_pixel,
        (max(v[2] for v in cold.values()) - min(v[0] for v in hot.values()) + 2)
        * laser_K_per_pixel,
    )
    trace = column_rows(black, range(1538, 1665), 509, 750)
    laser_time = rise_time(trace, center(cold), center(hot), Q(300) / Q("342.5"))

    # S10e. The lower traces overlap before heating. Use each S10f plateau rise to
    # locate its baseline and the late colour-specific row to locate its plateau.
    times = []
    colours = [
        (0, 0, 0),
        (237, 48, 53),
        (250, 182, 60),
        (128, 152, 90),
        (112, 133, 187),
    ]
    for delta, colour in zip(rises, colours, strict=True):
        coloured = np.max(np.abs(rgb - colour), axis=2) < 18
        rows = column_rows(coloured, range(100, 285), 488, 750)
        hot_y = center({x: v for x, v in rows.items() if 249 <= x <= 278})
        cold_y = hot_y + delta * Q(301) / 16
        times.append(rise_time(rows, cold_y, hot_y, Q(400) / 352))
    return {
        "supplement_sha256": DOCX_HASH,
        "electric_rises_K": rises,
        "electric_plotted_powers_W": powers,
        **spectral,
        "laser_rise_K": rise,
        "laser_rise_stroke_range_K": stroke_range,
        "electric_20_to_80_s": times,
        "laser_20_to_80_s": laser_time,
    }


def journal_pairs(path):
    import pymupdf

    data = path.read_bytes()
    if hashlib.sha256(data).hexdigest() != JOURNAL_HASH:
        raise ValueError("This extraction uses the authors' copy of the published PRL.")
    with pymupdf.open(stream=data, filetype="pdf") as doc:
        drawings = doc[2].get_drawings()
    (curve,) = [
        d
        for d in drawings
        if d["color"] == (0, 1, 0) and 405 < d["rect"].y0 < 410 and d["rect"].x0 > 350
    ]
    points = []
    for draw in drawings:
        if draw["type"] != "fs" or draw["color"] != (1, 0, 0):
            continue
        r = draw["rect"]
        x, y = (r.x0 + r.x1) / 2, (r.y0 + r.y1) / 2
        if not (451.324 < x < 550.812 and 405 < y < 486):
            continue
        # The publisher encoded parts of the drawn reference as cubic Bézier paths.
        segment = next(s for s in curve["items"] if s[1].x <= x <= s[-1].x)
        if segment[0] == "l":
            a, b = segment[1:]
            model_y = a.y + (b.y - a.y) * (x - a.x) / (b.x - a.x)
        else:
            assert segment[0] == "c"
            vertices = np.asarray([tuple(v) for v in segment[1:]])
            low, high = 0.0, 1.0
            for _ in range(48):
                t = (low + high) / 2
                weights = [
                    (1 - t) ** 3,
                    3 * t * (1 - t) ** 2,
                    3 * t * t * (1 - t),
                    t**3,
                ]
                model_x, model_y = weights @ vertices
                if model_x < x:
                    low = t
                else:
                    high = t
        scale = 0.6 / (581.821 - 409.996)
        delay = round((x - 451.324) * 300 / (550.812 - 451.324))
        points.append(
            [
                delay,
                format((581.821 - y) * scale, ".7g"),
                format((581.821 - model_y) * scale, ".7g"),
            ]
        )
    return points


def emitted_light(path, journal):
    """Digitize visible red data centres on the two log axes of Lui et al., Fig. 1b."""
    import pymupdf

    data = path.read_bytes()
    if hashlib.sha256(data).hexdigest() != EMISSION_HASH:
        raise ValueError("This extraction uses the arXiv PDF of Lui et al.")
    points = []
    pairs = []
    with pymupdf.open(stream=data, filetype="pdf") as doc:
        for drawing in doc[1].get_drawings():
            r = drawing["rect"]
            x, y = (r.x0 + r.x1) / 2, (r.y0 + r.y1) / 2
            if drawing["type"] != "fs" or drawing["color"] != (1, 0, 0):
                continue
            if not (107.94 < x < 254.66 and 226 < y < 343.79) or (
                135 < x < 148 and y < 243
            ):
                continue  # Some points lie outside the clipping rectangle; exclude the legend.
            absorbed = 0.1 * 4 ** ((x - 147.46922) / (254.65157 - 147.46922))
            visible = 0.01 * 100 ** ((326.4955 - y) / (326.4955 - 230.0763))
            points.append([format(absorbed, ".6g"), format(visible, ".6g")])
        drawings = doc[3].get_drawings()
        (curve,) = [
            d
            for d in drawings
            if d["color"] == (0, 1, 0)
            and 370 < d["rect"].x0 < 380
            and d["rect"].y1 < 140
            and len(d["items"]) > 10
        ]
        vertices = [curve["items"][0][1]] + [line[2] for line in curve["items"]]
        xs, ys = zip(*vertices, strict=True)
        for drawing in drawings:
            if drawing["type"] != "fs" or drawing["color"] != (1, 0, 0):
                continue
            r = drawing["rect"]
            x, y = (r.x0 + r.x1) / 2, (r.y0 + r.y1) / 2
            if not (457.44153 < x < 540.32019 and 75 < y < 147):
                continue
            delay = round((x - 457.44153) * 300 / (540.32019 - 457.44153))
            scale = 0.8 / (188.22354 - 55.90414)
            observed = (188.22354 - y) * scale
            model = (188.22354 - np.interp(x, xs, ys)) * scale
            pairs.append([delay, format(observed, ".7g"), format(model, ".7g")])
    return {
        "preprint_sha256": EMISSION_HASH,
        "journal_sha256": JOURNAL_HASH,
        "columns": ["absorbed_J_m2", "emitted_1.7_to_3.5_eV_nJ_m2"],
        "points": points,
        "pair_columns": ["positive_delay_fs", "observed_nJ_m2", "authors_curve_nJ_m2"],
        "pairs": journal_pairs(journal),
        "preprint_pairs": pairs,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument(
        "--journal",
        type=Path,
        help="Published article PDF for the primary pulse-pair trace.",
    )
    parser.add_argument(
        "--emission",
        action="store_true",
        help="Read the Lui preprint instead of the Gu supplement.",
    )
    args = parser.parse_args()
    if args.emission and not args.journal:
        parser.error("--emission also needs the journal PDF via --journal")
    result = (
        emitted_light(args.source, args.journal)
        if args.emission
        else recover(args.source)
    )
    print(json.dumps(result, default=str, indent=2))
