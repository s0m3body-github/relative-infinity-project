"""Reproduce the white-dwarf velocity calibration from the original Gemini table and vector figure."""

import argparse
import csv
import hashlib
import re
import subprocess
import tarfile
import urllib.request
from math import cos, pi, sin, sqrt
from pathlib import Path
from xml.etree import ElementTree

from simulator.comparison import rows

HERE = Path(__file__).parent
ORBIT_DAYS = 0.3547907398724
PULSAR_SPEED = 21.103059
FIG_HASH = "12a04deaeec011cbc415de36b0129d064cd409ee9b827a73d15ebb110e77f9fc"
PAPER_HASH = "ac61e4e1c3a3c80af485a90cfa4b89c6b28d42364ed048a70d9143a34780d692"


def extract(archive):
    archive.mkdir(parents=True, exist_ok=True)
    for name, url in (
        ("optical.pdf", "https://arxiv.org/pdf/1204.3948v3"),
        ("optical-source.tar", "https://arxiv.org/src/1204.3948v3"),
    ):
        path = archive / name
        if not path.exists():
            with urllib.request.urlopen(url, timeout=45) as src:
                path.write_bytes(src.read())
    with tarfile.open(archive / "optical-source.tar") as bundle:
        pdf = bundle.extractfile("figure2.pdf").read()
    if (
        hashlib.sha256(pdf).hexdigest() != FIG_HASH
        or hashlib.sha256((archive / "optical.pdf").read_bytes()).hexdigest()
        != PAPER_HASH
    ):
        raise ValueError("Source edition differs from the checked paper")
    fig = archive / "velocity.pdf"
    fig.write_bytes(pdf)
    svg = archive / "velocity.svg"
    subprocess.run(["pdftocairo", "-svg", str(fig), str(svg)], check=True)
    raw = subprocess.check_output(
        ["pdftotext", "-raw", str(archive / "optical.pdf"), "-"], text=True
    ).replace("−", "-")
    tab = []
    for line in raw.splitlines():
        m = re.search(
            r"(5\d{4}\.\d+)\s+(0\.\d+)\s+([+-]?\d+(?:\.\d+)?) ± [\d.]+(?:, \+61 ± 5)?\s+([+-]?\d+) ± (\d+)\s+([+-]?\d+) ± (\d+)",
            line,
        )
        if m:
            tab.append(m.groups())
    xs = []
    ys = []
    bars = []
    for p in ElementTree.parse(svg).getroot().iter("{http://www.w3.org/2000/svg}path"):
        path = p.get("d", "")
        if not re.fullmatch(r"[ML\d .-]+", path):
            continue
        coords = list(map(float, re.findall(r"[-+]?\d+(?:\.\d+)?", path)))
        if len(coords) != 4:
            continue
        x, y, xx, yy = coords
        if y == 58.5 and yy == 62.5:
            xs.append(x)
        if x == 73.125 and xx == 77.125:
            ys.append(y)
        if p.get("stroke-width") == "1" and x == xx and 10 < yy - y < 130:
            bars.append((x, (y + yy) / 2, (yy - y) / 2, p.get("stroke")))
    if (len(tab), len(xs), len(ys), len(bars)) != (19, 5, 8, 38):
        raise ValueError("Missing or repeated source records")
    x0 = sorted(xs)[2]
    dx = (max(xs) - min(xs)) / 2
    dy = (max(ys) - min(ys)) / 350
    y0 = sorted(ys)[4]
    positive = [
        ((x - x0) / dx, (y - y0) / dy, err / dy, color)
        for x, y, err, color in bars
        if x > x0
    ]
    out = []
    for mjd, phase, comp, wd, wd_err, delta, err in tab:
        matches = [b for b in positive if abs(float(phase) - b[0]) < 0.00015]
        if len(matches) != 1:
            raise ValueError(
                "Cannot match a printed phase to exactly one positive-phase marker"
            )
        ph, vel, sigma, color = matches[0]
        role = {
            "rgb(0%, 0%, 0%)": "Gemini fit",
            "rgb(100%, 0%, 0%)": "Gemini excluded",
            "rgb(0%, 0%, 100%)": "Keck control",
        }[color]
        out.append(
            {
                "mjd": mjd,
                "phase": phase,
                "comparison_kms": comp,
                "wd_kms": wd,
                "wd_error_kms": wd_err,
                "differential_kms": delta,
                "error_kms": err,
                "figure_phase": f"{ph:.7f}",
                "figure_velocity_kms": f"{vel:.5f}",
                "figure_error_kms": f"{sigma:.5f}",
                "role": role,
            }
        )
    return out


def fit(points, kind):
    samples = []
    for r in points:
        if kind == "figure":
            phase, vel, err = (
                float(r[k])
                for k in ("figure_phase", "figure_velocity_kms", "figure_error_kms")
            )
        else:
            phase, err = float(r["phase"]), float(r["error_kms"])
            vel = float(r["differential_kms"])
            if kind == "subtracted":
                vel = float(r["wd_kms"]) - float(r["comparison_kms"])
            elif kind == "white_dwarf":
                vel = float(r["wd_kms"])
        samples.append((-cos(2 * pi * phase), vel, 1 / err**2))
    w = sum(v for _, _, v in samples)
    xm = sum(x * v for x, _, v in samples) / w
    ym = sum(y * v for _, y, v in samples) / w
    xx = sum(v * (x - xm) ** 2 for x, _, v in samples)
    amplitude = sum(v * (x - xm) * (y - ym) for x, y, v in samples) / xx
    offset = ym - amplitude * xm
    reduced = sum(v * (y - offset - amplitude * x) ** 2 for x, y, v in samples) / (
        len(samples) - 2
    )
    s = pi * 3720 / (ORBIT_DAYS * 86400)
    correction = s / sin(s)
    error = sqrt(reduced / xx)
    return {
        "records": len(samples),
        "amplitude_kms": amplitude,
        "amplitude_error_rescaled_kms": error,
        "offset_kms": offset,
        "reduced_chi_square": reduced,
        "exposure_correction": correction,
        "q_if_already_corrected": amplitude / PULSAR_SPEED,
        "q_error_if_already_corrected": error / PULSAR_SPEED,
        "q_if_unadjusted": amplitude * correction / PULSAR_SPEED,
        "q_error_if_unadjusted": error * correction / PULSAR_SPEED,
    }


def reductions():
    points = rows(HERE / "velocities.csv")
    result = {}
    for group in ("selected", "all_gemini"):
        selection = [
            r
            for r in points
            if r["role"] == "Gemini fit"
            or (group == "all_gemini" and r["role"] == "Gemini excluded")
        ]
        result[group] = {
            k: fit(selection, k)
            for k in ("figure", "printed", "subtracted", "white_dwarf")
        }
    result["component_disagreements_over_2_kms"] = [
        r["mjd"]
        for r in points
        if abs(
            float(r["differential_kms"])
            - float(r["wd_kms"])
            + float(r["comparison_kms"])
        )
        > 2
    ]
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", required=True, type=Path)
    parser.add_argument("--out", required=True, type=Path)
    args = parser.parse_args()
    records = extract(args.archive)
    args.out.parent.mkdir(parents=True, exist_ok=True)
    with args.out.open("w", newline="") as out:
        wr = csv.DictWriter(out, fieldnames=records[0], lineterminator="\n")
        wr.writeheader()
        wr.writerows(records)
