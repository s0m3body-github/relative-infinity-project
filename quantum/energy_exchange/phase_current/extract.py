"""Read the measured vector curves and open circles from published Fig. 4b,c."""

import argparse
import hashlib
import re
import subprocess
import tempfile
import xml.etree.ElementTree as ET
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
HASH = "eff098b1861b28ad2b61af5f5474ab8a9e77a099aaf41dc54902e5446d132c64"


def extract(pdf, out):
    assert hashlib.sha256(pdf.read_bytes()).hexdigest() == HASH
    out.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory() as temp:
        svg = Path(temp) / "figure.svg"
        subprocess.run(
            ["pdftocairo", "-f", "5", "-l", "5", "-svg", str(pdf), str(svg)], check=True
        )
        paths = ET.parse(svg).findall(".//{*}path[@stroke]")
    # Coordinates in the common, untransformed PDF path frame. Calibrate on
    # labeled ticks (0,120 ns; 0.2,0.7; and 0,250 MHz on each summary axis).
    labels = {0: 28.4, 1: 59.9, 2: 91.5, 3: 123.0}
    curves, circles = [], []
    for p in paths:
        d = p.get("d")
        xy = np.array(re.findall(r"-?\d+(?:\.\d+)?", d), dtype=float).reshape(-1, 2)
        if 245 < len(xy) <= 251 and 161 < xy[0, 0] < 162 and 314 < xy[-1, 0] < 315:
            color = np.array(re.findall(r"[\d.]+", p.get("stroke")), dtype=float)
            key = (
                3
                if color[0] > 80
                else 2
                if color[0] > 10
                else 0
                if color[2] > 90
                else 1
            )
            t = (xy[:, 0] - 161.449831) * 120 / (314.380686 - 161.449831)
            y = 0.2 + (xy[:, 1] - 536.711263) * 0.5 / (611.383326 - 536.711263)
            curves.extend(zip(np.full(len(t), labels[key]), t, y, strict=True))
        if (
            " C " in d
            and 350 < xy[0, 0] < 445
            and 540 < xy[0, 1] < 616
            and len(xy) == 14
        ):
            x, y = (xy.min(0) + xy.max(0)) / 2
            circles.append(
                (
                    (x - 349.665201) * 250 / (440.436484 - 349.665201),
                    (y - 538.792115) * 250 / (611.919184 - 538.792115),
                )
            )
    assert (
        len(curves) == 999 and len(circles) == 14 and len({x[0] for x in curves}) == 4
    )
    np.savetxt(
        out / "ramsey_curves.csv",
        sorted(curves),
        fmt="%.7f",
        delimiter=",",
        header="nominal_detuning_MHz,delay_ns,displaced_readout",
        comments="",
    )
    np.savetxt(
        out / "ramsey_frequencies.csv",
        sorted(circles),
        fmt="%.7f",
        delimiter=",",
        header="detuning_MHz,observed_MHz",
        comments="",
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("pdf", type=Path)
    parser.add_argument("--out", type=Path, default=HERE / "data")
    args = parser.parse_args()
    extract(args.pdf, args.out)
