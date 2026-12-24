"""Write the signed comparison and a figure of data and predicted contrasts."""

import csv
from pathlib import Path

from simulator.evidence import rows, triangle_circulation

HERE = Path(__file__).parent
if __name__ == "__main__":
    measured = rows(HERE / "figure2.csv")
    points = triangle_circulation()["comparison"]["points"]
    with (HERE / "comparison.csv").open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=points[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(points)

    def x(value):
        return 270 + 205 * float(value)

    svg = [
        '<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 510 225" font-family="DejaVu Sans,sans-serif" font-size="12" fill="#183838">',
        "<title>Measured and calculated destination contrast</title>",
        '<path d="M65 26V173 M270 26V173 M475 26V173" stroke="#d4deda"/>',
    ]
    for i, (row, point) in enumerate(zip(measured, points, strict=True)):
        y = 34 + i * 24
        phase = {1: "+π/2", 0: "0", -1: "−π/2"}[int(row["phase"])]
        svg.append(
            f'<text x="61" y="{y + 4}" text-anchor="end">{phase}, {row["time_ns"]}</text>'
        )
        svg.append(
            f'<path d="M{x(row["graphic_low"])} {y} H{x(row["graphic_high"])}" stroke="#287567" stroke-width="2"/>'
        )
        svg.append(
            f'<circle cx="{x(point["observed"])}" cy="{y}" r="3.5" fill="#287567"/>'
        )
        pos = x(point["hajduch"])
        svg.append(
            f'<path d="M{pos - 3} {y - 3} l6 6 m-6 0 l6 -6" stroke="#a14319" stroke-width="1.7"/>'
        )
    svg.extend(
        [
            '<g text-anchor="middle"><text x="65" y="190">−1</text><text x="270" y="190">0</text><text x="475" y="190">+1</text></g>',
            '<text x="65" y="215">● Measured, with graphical reading range</text>',
            '<text x="346" y="215" fill="#a14319">× Finite prediction</text></svg>',
        ]
    )
    (HERE / "contrast.svg").write_text("\n".join(svg) + "\n")
