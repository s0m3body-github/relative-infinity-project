"""Reproduce the two signed phase-step plots in Cheinet et al., Fig. 3."""

import csv
import hashlib
import json
from math import copysign, fsum, pi, sin, sqrt
from pathlib import Path
import re
import subprocess
import sys
import tempfile
import xml.etree.ElementTree as ET

from . import bragg_exchange as b

PDF_SHA = "6cdeffe0c8a5ad085b3232eeae8cf57313908ec9950cf48ff5bc83ced60725da"
DATA = Path(__file__).with_name("cheinet-fig3.csv")
NUMBER = re.compile(r"[-+]?(?:\d*\.\d+|\d+)(?:[eE][-+]?\d+)?")


def extract(pdf, dest):
    if hashlib.sha256(Path(pdf).read_bytes()).hexdigest() != PDF_SHA:
        raise ValueError("Use the archived arXiv Fig. 3 source PDF.")
    with tempfile.TemporaryDirectory() as tmp:
        svg = Path(tmp) / "page.svg"
        subprocess.run(
            ["pdftocairo", "-f", "6", "-l", "6", "-svg", pdf, svg], check=True
        )
        paths = {"main": [], "inset": []}
        line = {}
        for el in ET.parse(svg).getroot().iter():
            width = el.get("stroke-width")
            if not el.tag.endswith("path") or width not in ("2.86416", "0.981636"):
                continue
            panel = "main" if width == "2.86416" else "inset"
            a, bx, c, d, x0, y0 = map(float, NUMBER.findall(el.attrib["transform"]))
            v = list(map(float, NUMBER.findall(el.attrib["d"])))
            xy = [
                (a * x + c * y + x0, bx * x + d * y + y0)
                for x, y in zip(v[::2], v[1::2], strict=True)
            ]
            if len(xy) > 2:
                line[panel] = xy
            elif (
                0.95 < (xy[1][1] - xy[0][1]) < 3.4 and abs(xy[1][0] - xy[0][0]) < 0.001
            ):
                paths[panel].append((xy[0][0], (xy[1][1] + xy[0][1]) / 2))
    if tuple(map(len, paths.values())) != (256, 61) or len(line["inset"]) != 200:
        raise ValueError("Missing experimental crosses or reference curve.")
    # Page coordinates of major labelled ticks, in PDF points. The inset
    # resolves the first pulse; the main-panel time quantization is much coarser.
    axes = {
        "main": (216.0078, 423.2344, -15000.0, 20000.0, 262.2109, 327.2148),
        "inset": (343.0547, 408.1758, -5020.0, -4960.0, 272.8437, 319.3711),
    }
    with Path(dest).open("w", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(["panel", "time_us", "observed", "printed_reference"])
        for panel, points in paths.items():
            x1, x2, t1, t2, z, m = axes[panel]
            for x, y in sorted(points):
                time = t1 + (x - x1) * (t2 - t1) / (x2 - x1)
                theory = None
                for (u, p), (v, q) in zip(line[panel], line[panel][1:]):
                    if u <= x <= v and v > u:
                        theory = (p + (x - u) * (q - p) / (v - u) - z) / (z - m)
                        break
                writer.writerow(
                    (
                        panel,
                        f"{time:.6f}",
                        f"{(y-z)/(z-m):.7f}",
                        "" if theory is None else f"{theory:.7f}",
                    )
                )


def analytic(t):
    u = abs(t)
    if u < 20:
        g = sin(pi * u / 40)
    elif u < 4990:
        g = 1.0
    elif u < 5010:
        g = sin(pi * (5010 - u) / 40)
    else:
        g = 0.0
    return copysign(g, t)


def score():
    with DATA.open(newline="") as stream:
        archive = list(csv.DictReader(stream))
    rows = []
    for r in archive:
        t, y = float(r["time_us"]), float(r["observed"])
        # Set the inset pulse onset from the independently drawn solid curve.
        shift = 10.0 if r["panel"] == "inset" else 0.0
        local = t - shift
        step = (1 if local >= 0 else -1) if abs(local) < 5000 else 0
        rows.append(
            dict(
                panel=r["panel"],
                time_us=t,
                observed=y,
                pulse=b.phase_step(t, 0.107, shift_us=shift),
                text_time_pulse=b.phase_step(t, 0.107),
                infinitesimal=analytic(local),
                instantaneous=step,
                printed=(
                    float(r["printed_reference"]) if r["printed_reference"] else None
                ),
            )
        )
    summary = {}
    for panel in ("main", "inset"):
        samples = [r for r in rows if r["panel"] == panel]

        def summarize(key):
            errors = [r[key] - r["observed"] for r in samples if r[key] is not None]
            return dict(
                count=len(errors),
                rms=sqrt(fsum(v * v for v in errors) / len(errors)),
                mean_signed=fsum(errors) / len(errors),
                max_abs=max(map(abs, errors)),
            )

        summary[panel] = {
            k: summarize(k)
            for k in (
                "pulse",
                "text_time_pulse",
                "instantaneous",
                "infinitesimal",
                "printed",
            )
        }
    return dict(
        pulse_area_rad=[pi / 2, pi, pi / 2],
        phase_step_rad=0.107,
        published_contrast=0.78,
        free_interval_us=4970.0,
        half_pulse_us=20.0,
        inset_registration_us=10.0,
        summary=summary,
        readings=rows,
    )


if __name__ == "__main__":
    if sys.argv[1:2] == ["extract"]:
        extract(sys.argv[2], sys.argv[3])
    else:
        print(json.dumps(score(), allow_nan=False))
