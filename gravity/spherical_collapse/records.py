"""Reproduce the emission and reception records, including signed clock differences."""

import argparse
import csv
from fractions import Fraction as F
from math import ceil, floor
from pathlib import Path

from . import collapse, reference


def decimal(value, places, upper):
    scale = 10**places
    integer = (ceil if upper else floor)(value * scale)
    whole, part = divmod(abs(integer), scale)
    return f"{'-' if integer < 0 else ''}{whole}.{part:0{places}d}"


def endpoints(interval, places, factor=1):
    return [
        decimal(x * factor, places, upper) for x, upper in zip(interval, (False, True))
    ]


def difference(a, b):
    return a[0] - b[1], a[1] - b[0]


def overlap(a, b):
    return max(a[0], b[0]) <= min(a[1], b[1])


def write_records(out):
    out.mkdir(parents=True, exist_ok=True)
    times = [F(n, 4) for n in range(int(4 * collapse.LAST_EMISSION) + 1)]
    gr = [reference.pulse(t) for t in times]
    with (out / "refinement.csv").open("w", newline="") as f:
        audit = csv.writer(f)
        audit.writerow(
            [
                "cells_per_unit_phase",
                "work_law",
                "emissions",
                "received",
                "max_arrival_width_ticks_upper",
                "max_surface_radius_width_Rs_upper",
                "surface_marginal_time_low",
                "surface_marginal_time_high",
            ]
        )
        previous = {}
        for n in (48, 96, 192, 384):
            for name in ("linear", "saturated"):
                grid = collapse.PulseGrid(n, saturated=name == "saturated")
                pulses = [grid.pulse(t) for t in times]
                for i, p in enumerate(pulses):
                    if name == "linear":
                        assert (p.arrival is None) == (gr[i].arrival is None)
                        assert overlap(p.radius, gr[i].radius)
                        assert p.arrival is None or overlap(p.arrival, gr[i].arrival)
                    else:
                        assert overlap(p.arrival, reference.saturated_arrival(times[i]))
                    if name in previous:
                        old = previous[name][i]
                        assert (old.arrival is None) == (p.arrival is None)
                        assert overlap(p.radius, old.radius)
                        assert p.arrival is None or overlap(p.arrival, old.arrival)
                previous[name] = pulses
                received = [p.arrival for p in pulses if p.arrival is not None]
                width = max((b - a) * collapse.TICKS for a, b in received)
                radius_width = max(p.radius[1] - p.radius[0] for p in pulses)
                crossing = (
                    endpoints(grid.crossing_time, 12)
                    if grid.crossing_time
                    else ["", ""]
                )
                audit.writerow(
                    [
                        n,
                        name,
                        len(times),
                        len(received),
                        decimal(width, 9, True),
                        decimal(radius_width, 12, True),
                        *crossing,
                    ]
                )
                if n == 384:
                    assert width < F(1, 100)

    with (out / "pulses.csv").open("w", newline="") as f:
        table = csv.writer(f)
        header = ["surface_tick", "surface_time_Rs_over_c"]
        for model in ("linear", "saturated", "gr"):
            header += [
                f"{model}_{field}"
                for field in (
                    "R_low",
                    "R_high",
                    "fate",
                    "arrival_tick_low",
                    "arrival_tick_high",
                )
            ]
        for model in ("linear", "saturated"):
            header += [f"{model}_minus_gr_tick_low", f"{model}_minus_gr_tick_high"]
        table.writerow(header)
        for t, first, second, standard in zip(
            times, previous["linear"], previous["saturated"], gr, strict=True
        ):
            row = [int(collapse.TICKS * t), str(t)]
            for p in (first, second, standard):
                row.extend(endpoints(p.radius, 10))
                if p.arrival is None:
                    row.extend(["trapped", "", ""])
                else:
                    row.extend(["received", *endpoints(p.arrival, 7, collapse.TICKS)])
            for p in (first, second):
                if p.arrival is not None and standard.arrival is not None:
                    row.extend(
                        endpoints(
                            difference(p.arrival, standard.arrival), 7, collapse.TICKS
                        )
                    )
                else:
                    row.extend(["", ""])
            table.writerow(row)

    with (out / "events.csv").open("w", newline="") as f:
        table = csv.writer(f)
        table.writerow(["event", "clock", "time_low_Rs_over_c", "time_high_Rs_over_c"])
        for event, clock, time in (
            (
                "central escape boundary, permanent dust exterior",
                "center",
                reference.center_boundary_time(),
            ),
            (
                "central flash at tick 190000 crosses surface, smooth branch",
                "surface",
                reference.central_surface(F(95, 2))[0],
            ),
            ("surface at onset of saturation", "surface", reference.proper_time(F(2))),
            ("surface marginal, smooth branch", "surface", reference.proper_time(F(3))),
            (
                "first focusing, smooth homogeneous dust",
                "dust",
                (
                    collapse.RELEASE * reference.ROOT[0] * reference.PI[0] / 2,
                    collapse.RELEASE * reference.ROOT[1] * reference.PI[1] / 2,
                ),
            ),
        ):
            table.writerow([event, clock, *endpoints(time, 12)])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=Path("build/spherical-collapse"))
    write_records(parser.parse_args().out)
