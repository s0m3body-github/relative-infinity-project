"""Read Williams 1998 Fig. 6 on its two tilted logarithmic axes, in native scan pixels."""

from pathlib import Path
from ... import records

SOURCE = "https://www.publish.csiro.au/ph/pdf/p98023#page=10"
PDF_SHA256 = "babaafb039d3b9041bef32d9b6b0b638024232cd0dc6cf30d91c28c737ebca24"
IMAGE_SHA256 = "ccdea11fee62ad971fafbcef85be1fc8cbd2614d544a3061e8d59916d10058f5"
FILE = Path(__file__).parent / "data/williams1998_fig6.csv"
LEFT = (293.0, 819.0, 1344.0, 1869.5)
RIGHT = (291.75, 817.5, 1342.3, 1867.5)


def cross_section(x, y):
    fraction = (x - 370) / (2143 - 370)
    ticks = [a + (b - a) * fraction for a, b in zip(LEFT, RIGHT, strict=True)]
    i = min(2, sum(y > tick for tick in ticks[1:]))
    return 10 ** (-i - (y - ticks[i]) / (ticks[i + 1] - ticks[i]))


def readings():
    for r in records.rows(FILE):
        x, y, top, bottom = (
            float(r[k]) for k in ("x", "center_y", "bar_top", "bar_bottom")
        )

        def at(y):
            return cross_section(x, y)

        row = dict(
            angle_deg=int(r["angle_deg"]),
            state=r["state"],
            observed=at(y),
            lower=at(bottom),
            upper=at(top),
            centre_range=[at(y + 3), at(y - 3)],
            outer_bar=[at(bottom + 3), at(top - 3)],
            inner_bar=[at(bottom - 3), at(top + 3)],
        )
        for k in ("wang", "scholz"):
            if not r[k + "_x1"]:
                row[k] = row[k + "_range"] = None
                continue
            x0, y0, x1, y1 = (float(r[k + "_" + j]) for j in ("x1", "y1", "x2", "y2"))
            if not x0 <= x <= x1:
                raise ValueError("The theoretical curve needs bracketing trace samples")
            yy = y0 + (y1 - y0) * (x - x0) / (x1 - x0)
            # Include trace thickness, sub-pixel abscissa and local interpolation sensitivity.
            allowance = (6 if k == "wang" else 8) if x1 - x0 < 100 else 12
            row[k] = at(yy)
            row[k + "_range"] = [at(yy + allowance), at(yy - allowance)]
        yield row
