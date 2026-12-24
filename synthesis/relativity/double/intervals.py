"""Chart the quoted intervals and the conditional predictions on two distinct scales."""

import json
from . import orbit as o
from .study import BUILD


def draw():
    sweep = json.loads((BUILD / "local-transfer-32768.json").read_bytes())
    pieces = [
        '<svg xmlns="http://www.w3.org/2000/svg" width="1040" height="734" viewBox="0 0 1040 734">',
        '<rect width="100%" height="100%" fill="#fbfcfc"/>',
        '<g font-family="DejaVu Sans, sans-serif" fill="#192d3e">',
    ]

    def label(x, y, t, size=16, color="#192d3e", weight=400, anchor="start"):
        pieces.append(
            f'<text x="{x}" y="{y}" text-anchor="{anchor}" font-weight="{weight}" font-size="{size}" fill="{color}">{t}</text>'
        )

    blue = "#316ca6"
    teal = "#007868"
    orange = "#b05024"
    label(32, 44, "The Double Pulsar across instruments", 29, weight=700)
    label(
        32,
        74,
        "Bars span two quoted errors. Green shows conditional calculations. Shared data enter several rows.",
        17,
    )

    def panel(title, y, rows, xmin, xmax, step):
        label(32, y, title, 20, weight=700)

        def x(v):
            return 323 + 491 * (v - xmin) / (xmax - xmin)

        for k in range(round((xmax - xmin) / step) + 1):
            v = xmin + k * step
            pieces.append(f'<path d="M{x(v)} {y+34}v{len(rows)*32}" stroke="#d7e2e8"/>')
            label(x(v), y + 26, f"{v:g}", 14, anchor="middle")
        for j, (name, limits, color) in enumerate(rows):
            cy = y + 50 + j * 32
            low, high = limits
            label(32, cy + 6, name)
            pieces.append(
                f'<path d="M{x(low)} {cy}H{x(high)}" stroke="{color}" stroke-width="8" stroke-linecap="round"/>'
            )
            label(1005, cy + 6, f"{low:.3f} – {high:.3f}", 16, color, anchor="end")

    panel(
        "Absolute tilt from edge-on, degrees",
        117,
        [
            ("Coles scintillation", o.bounds("coles"), blue),
            ("Lower eclipse geometry", o.bounds("eclipse"), orange),
            ("Kramer timing", sorted(map(o.tilt, o.bounds("zs"))), blue),
            ("Hu timing, trimmed", sorted(map(o.tilt, o.bounds("zs_h"))), blue),
            ("Rickett scintillation", o.RICKETT, blue),
            ("Kramer polarization", o.bounds("polarization"), blue),
            (
                "Without either delay shape",
                (o.ALL_GEOMETRY[0], sweep["blind_limit"][1]),
                teal,
            ),
        ],
        0,
        3,
        0.5,
    )
    panel(
        "Precession of pulsar B, degrees per year",
        422,
        [
            ("Breton eclipses", o.bounds("spin_breton"), blue),
            ("Lower hierarchical", o.bounds("spin"), blue),
            ("Lower subband", o.bounds("spin_subband"), blue),
            ("Lower iterative", o.bounds("spin_iterative"), orange),
            ("Earth calibration", o.spin_bounds()["precession"], teal),
        ],
        3,
        6.5,
        0.5,
    )
    label(
        32,
        664,
        "The Earth-calibrated upper bound is 5.098°/yr. The iterative eclipse interval starts at 5.110°/yr.",
        17,
        weight=700,
    )
    label(
        32,
        698,
        "Tilt limits use the timing shape transformation. The shape-free row spans the sampled solutions.",
        16,
    )
    pieces.append("</g></svg>")
    (BUILD / "intervals.svg").write_text("\n".join(pieces) + "\n")


if __name__ == "__main__":
    draw()
