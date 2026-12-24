"""Counts in a finite material receiver after the source has passed the ordinary horizon."""

import argparse
import csv
from fractions import Fraction as F
from math import ceil
from pathlib import Path

from gravity.spherical_collapse.falling_exchange.clocks import ClockGrid
from gravity.spherical_collapse.falling_exchange.receiver import local_signal
from gravity.spherical_collapse.falling_exchange.records import columns, pair


def reproduce(out):
    grid = ClockGrid(384)
    with out.open("w", newline="") as fp:
        table = csv.writer(fp)
        table.writerow(
            [
                "source_tick",
                "first_site",
                "cells_per_Rs",
                "launch",
                "detector",
                "elapsed_network_time",
                *columns("detected", "returned", "remaining", "norm_squared"),
            ]
        )
        for tick in (196000, 197000):
            radius = grid.pulse(tick).radius
            first = F(ceil(10**6 * radius.high), 10**6)
            for n in (8, 16):
                for launch in (
                    ("point",) if tick == 196000 else ("point", "even", "odd")
                ):
                    for detector in ("point", "even", "odd"):
                        r = local_signal(n, first, launch=launch, detector=detector)
                        assert r["final_norm"].contains(1)
                        table.writerow(
                            [
                                tick,
                                first,
                                n,
                                launch,
                                detector,
                                r["elapsed"],
                                *(
                                    v
                                    for k in (
                                        "detected",
                                        "returned",
                                        "remaining",
                                        "final_norm",
                                    )
                                    for v in pair(r[k])
                                ),
                            ]
                        )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("out", type=Path)
    reproduce(p.parse_args().out)
