"""Reproduce the two arrival trains, shell deposits, lattice transfer and filter bounds."""

import argparse
import csv
from fractions import Fraction as F
from math import lcm
from pathlib import Path

from gravity.spherical_collapse.exterior.interval import I
from gravity.spherical_collapse.records import decimal, endpoints

from . import clocks, delivery, filters, packet, transport

PARENT = Path(__file__).resolve().parents[1]
PULSES = PARENT / "results/pulses.csv"


def pair(v, places=9):
    return endpoints((v.low, v.high), places) if v is not None else ["", ""]


def columns(*names):
    return [f"{n}_{end}" for n in names for end in ("low", "high")]


def grid_records(out):
    with PULSES.open() as f:
        reference = list(csv.DictReader(f))
    previous = None
    with (out / "refinement.csv").open("w", newline="") as f:
        t = csv.writer(f)
        t.writerow(
            [
                "cells_per_infall_speed",
                "ordinary_received",
                "staggered_received",
                "widest_ordinary_tick_interval",
                "widest_staggered_tick_interval",
                *columns("crossing_tick", "first_fast_minus_first_ordinary_tick"),
            ]
        )
        for n in (48, 96, 192, 384):
            grid = clocks.ClockGrid(n)
            pulses = [grid.pulse(int(s["surface_tick"])) for s in reference]
            for i, (pulse, row) in enumerate(zip(pulses, reference, strict=True)):
                assert pulse.radius.overlaps(I(row["gr_R_low"], row["gr_R_high"]))
                assert (pulse.ordinary is None) == (row["gr_fate"] == "trapped")
                if pulse.ordinary is not None:
                    assert pulse.ordinary.overlaps(
                        I(row["gr_arrival_tick_low"], row["gr_arrival_tick_high"])
                    )
                if previous is not None:
                    assert pulse.fast.overlaps(previous[i].fast)
            ordinary = [p.ordinary for p in pulses if p.ordinary is not None]
            widths = [
                max(v.high - v.low for v in group)
                for group in (ordinary, [p.fast for p in pulses])
            ]
            t.writerow(
                [
                    n,
                    len(ordinary),
                    len(pulses),
                    *[decimal(v, 9, True) for v in widths],
                    *pair(grid.crossing()),
                    *pair(grid.first_fast),
                ]
            )
            previous = pulses
    with (out / "pulses.csv").open("w", newline="") as f:
        t = csv.writer(f)
        t.writerow(
            [
                "surface_tick",
                *columns(
                    "surface_radius_Rs",
                    "source_clock_per_network_time",
                    "ordinary_arrival_tick",
                    "gr_arrival_tick",
                    "ordinary_minus_gr_tick",
                    "staggered_arrival_same_zero_tick",
                    "staggered_minus_gr_tick",
                ),
            ]
        )
        for p, row in zip(pulses, reference, strict=True):
            gr = (
                I(row["gr_arrival_tick_low"], row["gr_arrival_tick_high"])
                if p.ordinary is not None
                else None
            )
            t.writerow(
                [
                    row["surface_tick"],
                    *pair(p.radius),
                    *pair(p.source_clock_rate),
                    *pair(p.ordinary),
                    *pair(gr),
                    *pair(p.ordinary - gr if gr is not None else None),
                    *pair(p.fast),
                    *pair(p.fast - gr if gr is not None else None),
                ]
            )
    late = grid.pulse(196000)
    cert = delivery.certificate(late.radius)
    with (out / "delivery.csv").open("w", newline="") as fp:
        t = csv.writer(fp)
        t.writerow(
            [
                "emission_tick",
                "cells_per_Rs",
                "slots_per_bank",
                *columns(
                    "prepared_radius_Rs", "receiver_radius_Rs", "receiver_time_tick"
                ),
                "relative_spatial_error_upper",
                "relative_load_error_upper",
                "probability_in_receiver_lower",
            ]
        )
        t.writerow(
            [
                196000,
                cert["cells_per_Rs"],
                cert["slots_per_bank"],
                *pair(cert["launch_radius"]),
                *pair(cert["receiver_radius"]),
                *pair(late.fast),
                decimal(cert["relative_spatial_error"], 12, True),
                decimal(cert["relative_occupancy_error"], 12, True),
                decimal(cert["delivery_probability_low"], 12, False),
            ]
        )
    with (out / "mirror.csv").open("w", newline="") as f:
        t = csv.writer(f)
        t.writerow(
            [
                "panels",
                *columns(
                    "ordinary_ticks", "converted_ticks", "converted_minus_ordinary"
                ),
            ]
        )
        for n in (16, 32, 64):
            ordinary, converted = clocks.converted_echo(n)
            t.writerow(
                [n, *pair(ordinary), *pair(converted), *pair(converted - ordinary)]
            )


def local_records(out):
    with (out / "deposits.csv").open("w", newline="") as f:
        t = csv.writer(f)
        t.writerow(
            [
                "exposed_shell",
                "flux",
                "slots_per_bank",
                "load_per_slot",
                "deposit_marks",
                "reservoir_debit_total",
                "exterior_change_matched",
                "nearest_exterior_change_empty",
                "second_exterior_change_empty",
            ]
        )
        # Radius j/6 in source-radius units. Three banks suffice down to j=3.
        n = lcm(*range(3, 14))
        flux = 6
        loads = [F(flux, 12), F(flux, 13)]
        debit = 0
        for shell in range(11, 2, -1):
            exposed = transport.expose(shell, loads, flux, n, 3)
            matched = transport.sweep(shell, exposed.load, flux)
            assert matched == exposed.load
            empty = transport.sweep(shell, [0, *loads], flux)
            debit += exposed.deposit
            t.writerow(
                [
                    shell,
                    flux,
                    n,
                    matched[0],
                    exposed.deposit,
                    debit,
                    matched[1] - loads[0],
                    empty[1] - loads[0],
                    empty[2] - loads[1],
                ]
            )
            loads = matched
    with (out / "packets.csv").open("w", newline="") as f:
        t = csv.writer(f)
        t.writerow(
            [
                "cells_per_Rs",
                "slots_per_bank",
                "rail",
                "launch",
                "elapsed_network_time_Rs_over_c",
                *columns("probability_outside_Rs", "total_probability"),
                "normalized_state_error_upper",
            ]
        )
        for n in (120, 240, 480):
            for slots in (None, 32, 4096):
                for rail, stag, point in (
                    (1, False, False),
                    (-1, False, False),
                    (-1, True, False),
                    (-1, False, True),
                ):
                    r = packet.packet_record(n, rail, stag, point, slots)
                    assert r.norm.contains(1)
                    t.writerow(
                        [
                            n,
                            slots or "exact fractions",
                            rail,
                            "single_site"
                            if point
                            else "staggered"
                            if stag
                            else "smooth",
                            packet.DURATION,
                            *pair(r.probability, 14),
                            *pair(r.norm, 14),
                            decimal(r.relative_state_error, 14, True),
                        ]
                    )
    with (out / "filters.csv").open("w", newline="") as f:
        t = csv.writer(f)
        t.writerow(
            [
                "adjacent_launch_sites",
                *columns(
                    "minimum_fast_momentum_weight", "binomial_fast_momentum_weight"
                ),
            ]
        )
        for m in range(1, 18):
            best = filters.minimum_fast_weight(m)
            test = filters.binomial_weight(m)
            assert best.low <= test.high
            t.writerow([m, *pair(best, 15), *pair(test, 15)])


def reproduce(out):
    out.mkdir(parents=True, exist_ok=True)
    grid_records(out)
    local_records(out)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True)
    reproduce(parser.parse_args().out)
