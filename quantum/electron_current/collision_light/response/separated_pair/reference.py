"""Bray and Stelbovics 1992, Fig. 4 and Table II at 54.4 eV on matched channel sets."""

from pathlib import Path
from ... import generate

# Four measured powers on the 2s axis and five on the 2p axis in native pixels.
# They are shared by the neighbouring panels. The outer bounds allow two pixels of drift.
TICKS = {
    "s": ([1455, 1649, 1842.5, 2033], 0),
    "p": ([2234.5, 2375, 2515.5, 2656.5, 2798.5], 1),
}
# All trace ink around each nominal column over x +/- 2 native pixels, including overlapping curves.
# A further two pixels per ordinate allow axis and trace placement.
PICKS = {
    "70CC": dict(
        x=[705, 1089],
        total=2.32,
        forward=[2248, 2270],
        s100=[1953, 1969],
        p100=[2751, 2762],
    ),
    "80CC": dict(
        x=[1473, 1856],
        total=2.26,
        forward=[2243, 2275],
        s100=[1958, 1969],
        p100=[2736, 2763],
    ),
}


def intensity(channel, y):
    ticks, e = TICKS[channel]
    i = min(len(ticks) - 2, sum(y > t for t in ticks[1:]))
    return 10 ** (e - i - (y - ticks[i]) / (ticks[i + 1] - ticks[i]))


def result(axis_allowance=2):
    out = {}
    for name, row in PICKS.items():

        def band(label):
            a, b = row[label]
            channel = "s" if label == "s100" else "p"
            return [
                intensity(channel, b + axis_allowance),
                intensity(channel, a - axis_allowance),
            ]

        p = band("forward")
        s100 = band("s100")
        p100 = band("p100")
        q = row["total"]
        dq = 0.005  # rounding to the last printed decimal
        out[name] = dict(
            **row,
            forward_range=p,
            integrated_interval=[q - dq, q + dq],
            shape_range=[p[0] / (q + dq), p[1] / (q - dq)],
            sum100_range=[s100[0] + p100[0], s100[1] + p100[1]],
            ratio100_range=[s100[0] / p100[1], s100[1] / p100[0]]
        )
    return out


if __name__ == "__main__":
    generate.save_json(
        Path(__file__).parent / "data/reference.json",
        dict(primary=result(), four_pixel_axis=result(4)),
    )
