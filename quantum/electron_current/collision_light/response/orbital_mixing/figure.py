"""Read the scanned log-energy plot in its native pixel frame with two sloping axes."""

import csv
from .contact import DATA


def ordinate(x, y):
    low = 1787.0 + (1777.5 - 1787.0) * (x - 725) / (2750 - 725)
    high = 559.5 + (545.0 - 559.5) * (x - 725) / (2750 - 725)
    return 0.24 * (low - y) / (low - high)


def abscissa(x, y):
    # The 10 and 1000 eV marks drift horizontally with height in the scan.
    fraction = (y - 350.0) / (1784.0 - 350.0)
    left = 710.5 + (724.0 - 710.5) * fraction
    right = 2770.0 + (2771.5 - 2770.0) * fraction
    return 10 ** (1 + 2 * (x - left) / (right - left))


def observations():
    result = []
    with (DATA / "fig6-pixels.csv").open() as f:
        for record in csv.DictReader(f):
            v = {k: float(x) for k, x in record.items()}
            x, y = v["x"], v["y"]
            result.append(
                dict(
                    energy=int(v["nominal_eV"]),
                    plotted_energy=abscissa(x, y),
                    pixel_energy_range=[abscissa(x + s * 6, y) for s in (-1, 1)],
                    observed=ordinate(x, y),
                    low=ordinate(x, v["bottom_cap"]),
                    high=ordinate(x, v["top_cap"]),
                    extraction=abs(ordinate(x, y + 3) - ordinate(x, y)),
                    reference=ordinate(x, v["born_y"]),
                    reference_extraction=(v["born_half_thickness"] + 3)
                    * abs(ordinate(x, y + 1) - ordinate(x, y)),
                )
            )
    return result
