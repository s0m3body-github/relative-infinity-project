"""Read two helium-star quadrupole spectra from Córsico & Althaus Fig. 18."""

import argparse
from cmath import exp
import hashlib
import json
from math import pi, sqrt
from pathlib import Path
import re
import subprocess
from xml.etree import ElementTree

from . import study

SOURCE = "https://arxiv.org/pdf/1408.6708"
PDF_SHA256 = "1232c44d1888df6c537f05701053804cfd7520ac01163f01da9c4d1ec2763c97"


def points(path):
    return [
        tuple(map(float, xy)) for xy in re.findall(r"[ML] ([-.\d]+) ([-.\d]+)", path)
    ]


def curves(svg):
    # Poppler SVG path coordinates before the common page transformation.
    # Major mass ticks 0.20 and 0.40, major log-period ticks 10, 100 and 1000 s.
    xlo, xhi = 1114.648438, 2686.210938
    ylo, ymid, yhi = 2510.078125, 3397.8125, 4285.546875
    branches = {m: {"f": [], "g": []} for m in (0.1706, 0.1762)}
    for path in ElementTree.parse(svg).iter("{http://www.w3.org/2000/svg}path"):
        family = {"rgb(0%, 0%, 0%)": "f", "rgb(100%, 0%, 0%)": "g"}.get(
            path.get("stroke")
        )
        if family is None:
            continue
        line = points(path.get("d", ""))
        # Whole curves in the lower-left figure. High g modes clipped above the frame
        # are unnecessary for bracketing the first crossing on either stellar sequence.
        if (
            len(line) != 14
            or abs(line[0][0] - 764) > 1
            or abs(line[-1][0] - 2963) > 1
            or not ylo < line[0][1] < 4709
        ):
            continue
        for mass, modes in branches.items():
            samples = [
                y
                for x, y in line
                if abs(0.2 + 0.2 * (x - xlo) / (xhi - xlo) - mass) < 0.00015
            ]
            if len(samples) != 1:
                raise ValueError("Mass vertices differ from the published sequence")
            modes[family].append(10 ** (1 + 2 * (samples[0] - ylo) / (yhi - ylo)))
    if abs((yhi + ylo) / 2 - ymid) > 0.02:
        raise ValueError("The logarithmic period calibration is inconsistent")
    for modes in branches.values():
        if len(modes["f"]) != 1 or len(modes["g"]) < 12:
            raise ValueError("Missing f or g branches in the digitized figure")
        modes["g"].sort()
    return branches


def clock_test(mass, modes):
    q = study.J0348_RATIO[0]
    period = study.pulsar_period()
    edge = float(study.prior.binary.chime_band()[2][0])
    prompt = study.pulsar_rate(study.LEGACY, mass, q, 0.065, 0)["reference"] * study.FS
    a = q * (q - 1) ** 2 / (4 * (1 + q) ** 3)

    def wave(time):
        return exp(-4j * pi * time / period)

    def at(time):
        return prompt * abs(1 - a + a * wave(time)) ** 2

    needed = study.crossing(lambda t: at(t) - edge, 0, period / 4)
    f = modes["f"][0]
    slow_index = next(i for i, t in enumerate(modes["g"]) if t > needed)
    slow = modes["g"][slow_index]

    def split(fraction):
        h = 1 - a + a * ((1 - fraction) * wave(f) + fraction * wave(slow))
        return prompt * abs(h) ** 2

    # Even a freely phased slow channel can change the total amplitude by at most 2a*share.
    # Allow the most favourable f-period reading within 1% of its graphical value.
    anywhere = max(0, (sqrt(at(f * 1.01) / prompt) - sqrt(edge / prompt)) / (2 * a))
    return dict(
        mass=mass,
        mass_ratio=q,
        fundamental_s=f,
        prompt_fs_s=prompt,
        fundamental_fs_s=at(f),
        minimum_return_s=needed,
        lower_g=dict(order=slow_index, seconds=modes["g"][slow_index - 1]),
        upper_g=dict(order=slow_index + 1, seconds=slow),
        required_share_at_upper_g=study.crossing(
            lambda share: split(share) - edge, 0, 1
        ),
        necessary_share_at_any_phase=anywhere,
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--pdf", required=True, type=Path)
    parser.add_argument("--out", required=True, type=Path)
    args = parser.parse_args()
    if hashlib.sha256(args.pdf.read_bytes()).hexdigest() != PDF_SHA256:
        raise ValueError("This extraction uses page 13 of the specified arXiv PDF")
    args.out.mkdir(parents=True, exist_ok=True)
    svg = args.out / "fig18.svg"
    subprocess.run(
        ["pdftocairo", "-f", "13", "-l", "13", "-svg", args.pdf, svg], check=True
    )
    grid = curves(svg)
    checks = [clock_test(mass, modes) for mass, modes in grid.items()]
    for row in checks:
        assert row["fundamental_s"] * 1.01 < row["minimum_return_s"]
        assert (
            row["lower_g"]["seconds"] * 1.01
            < row["minimum_return_s"]
            < row["upper_g"]["seconds"] * 0.99
        )
    output = dict(
        source=SOURCE,
        sha256=PDF_SHA256,
        figure=18,
        effective_temperature_K=9500,
        graphical_fractional_allowance=0.01,
        mode_checks=checks,
    )
    (args.out / "helium-models.json").write_text(
        json.dumps(output, indent=2, allow_nan=False) + "\n"
    )


if __name__ == "__main__":
    main()
