"""Read the native figures with independently calibrated tilted axes."""

import csv
from functools import cache
from .detector import DATA


def interpolate(x, x0, x1, y0, y1):
    return y0 + (y1 - y0) * (x - x0) / (x1 - x0)


@cache
def observations(figure):
    if figure == "ratio":
        filename = "fig4-ratio.csv"
        x0, x1 = 660, 2680
        zero = (1795.5, 1779.0)
        upper = (569.5, 550.0)
        value = 0.6
        y0, y1, left_ticks, right_ticks = 380, 1750, (631, 651.5), (2685, 2694.5)
        low_energy, high_energy = 10, 1000
    elif figure == "polarization":
        filename = "fig5-polarization.csv"
        x0, x1 = 823, 2845
        zero = (1366.5, 1355.0)
        upper = (539.5, 527.5)
        value = 0.4
        # Use the interior 50 and 200 eV graduations; the frame is offset from the energy ticks.
        y0, y1 = 345, 1752
        left_ticks = (1530 - 1407 * 0.007, 1530)
        right_ticks = (2149 - 1407 * 0.005, 2149)
        low_energy, high_energy = 50, 200
    else:
        raise ValueError(figure)
    result = {}
    with (DATA / filename).open() as stream:
        for record in csv.DictReader(stream):
            r = {k: float(v) for k, v in record.items()}
            x, y = r["x"], r["center"]
            z = interpolate(x, x0, x1, *zero)
            step = value / (z - interpolate(x, x0, x1, *upper))
            left, right = interpolate(y, y0, y1, *left_ticks), interpolate(
                y, y0, y1, *right_ticks
            )

            def energy(pixel):
                return low_energy * (high_energy / low_energy) ** (
                    (pixel - left) / (right - left)
                )

            row = dict(
                energy=int(r["energy"]),
                plotted_energy=energy(x),
                horizontal_pixel_range=[energy(x - 6), energy(x + 6)],
                observed=(z - y) * step,
                lower=(z - r["bottom_cap"]) * step,
                upper=(z - r["top_cap"]) * step,
                extraction=3 * step,
            )
            if "reference_y" in r:
                row.update(
                    reference=(z - r["reference_y"]) * step,
                    reference_extraction=(3 + r["reference_half_width"]) * step,
                )
            result[int(r["energy"])] = row
    return result
