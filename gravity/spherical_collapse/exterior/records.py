"""Reproduce the two-cloud material, light and clock records with outward bounds."""

import argparse
import csv
from fractions import Fraction as F
from pathlib import Path

from gravity.spherical_collapse.collapse import TICKS
from gravity.spherical_collapse.records import decimal, endpoints

from . import clouds, diamonds, radar, retarded
from .interval import I

RESOLUTIONS = (6, 12, 24, 48)
NATIVE = ("smooth", "saturated", "ruler")
LAWS = (*NATIVE, "retarded")


def bounds(interval):
    return endpoints((interval.low, interval.high), 10)


def headers(*names):
    return [f"{name}_{side}" for name in names for side in ("low", "high")]


def paired_at(law, cells):
    if law == "retarded":
        return [
            [retarded.echo(cloud, tick, cells) for tick in radar.EMISSIONS]
            for cloud in clouds.CLOUDS
        ]
    return [
        [ray.duration for ray in radar.echo_train(cloud, law, cells)]
        for cloud in clouds.CLOUDS
    ]


def echo_records(out):
    gr = radar.reference_ticks("smooth")
    previous = {}
    with (out / "refinement.csv").open("w", newline="") as fp:
        audit = csv.writer(fp)
        audit.writerow(
            [
                "cells",
                "law",
                "round_trips",
                "max_duration_width_ticks_upper",
                *headers(
                    "uniform_drift_ticks",
                    "concentrated_drift_ticks",
                    "final_concentrated_minus_uniform_ticks",
                ),
            ]
        )
        for n in RESOLUTIONS:
            for law in LAWS:
                pair = paired_at(law, n)
                widths = []
                for p, train in enumerate(pair):
                    for j, current in enumerate(train):
                        if law in previous:
                            assert current.overlaps(previous[law][p][j])
                        if law in ("smooth", "saturated"):
                            assert current.overlaps(radar.reference_ticks(law))
                        if law in NATIVE:
                            assert current.overlaps(pair[1 - p][j])
                        widths.append(current.high - current.low)
                drift = [train[-1] - train[0] for train in pair]
                difference = pair[1][-1] - pair[0][-1]
                audit.writerow(
                    [
                        n,
                        law,
                        len(widths),
                        decimal(max(widths), 10, True),
                        *bounds(drift[0]),
                        *bounds(drift[1]),
                        *bounds(difference),
                    ]
                )
                if n == RESOLUTIONS[-1]:
                    assert max(widths) < F(1, 100000)
                    if law == "ruler":
                        assert all(
                            F(-17, 100) < x.low < x.high < F(-15, 100) for x in drift
                        )
                    if law == "retarded":
                        assert difference.low > F(136, 100)
                previous[law] = pair
    with (out / "echoes.csv").open("w", newline="") as fp:
        rows = csv.writer(fp)
        rows.writerow(
            [
                "law",
                "cloud",
                "emission_tick",
                *headers(
                    "arrival_tick",
                    "duration_ticks",
                    "gr_ticks",
                    "duration_minus_gr_ticks",
                    "drift_since_first_ticks",
                    "concentrated_minus_uniform_ticks",
                    "comparison_bound_excess_ticks",
                ),
            ]
        )
        for law, pair in previous.items():
            for cloud, train in zip(clouds.CLOUDS, pair, strict=True):
                for j, (tick, duration) in enumerate(
                    zip(radar.EMISSIONS, train, strict=True)
                ):
                    excess = duration - gr
                    drift = duration - train[0] if j else I(0)
                    check = ["", ""]
                    if law == "retarded":
                        independently = retarded.excess_bounds(cloud, tick, 96)
                        assert independently.overlaps(excess)
                        check = bounds(independently)
                    rows.writerow(
                        [
                            law,
                            cloud.name,
                            tick,
                            *bounds(tick + duration),
                            *bounds(duration),
                            *bounds(gr),
                            *bounds(excess),
                            *bounds(drift),
                            *bounds(pair[1][j] - pair[0][j]),
                            *check,
                        ]
                    )


def material_records(out):
    with (out / "shells.csv").open("w", newline="") as fp:
        rows = csv.writer(fp)
        rows.writerow(
            [
                "cloud",
                "dust_work",
                "proper_time_Rs_over_c",
                "release_radius_Rs",
                "mass_increment_over_M",
                "enclosed_mass_over_M",
                *headers("radius_Rs", "speed_over_c"),
            ]
        )
        for cloud in clouds.CLOUDS:
            for law in ("smooth", "saturated"):
                for time in (0, 4, F(11, 2)):
                    prior = I(0)
                    for q, dm, mass, radius, speed in clouds.shell_state(
                        cloud, 12, time, law
                    ):
                        assert radius.low > prior.high and dm > 0
                        rows.writerow(
                            [
                                cloud.name,
                                law,
                                time,
                                q,
                                dm,
                                mass,
                                *bounds(radius),
                                *bounds(speed),
                            ]
                        )
                        prior = radius


def event_records(out):
    with (out / "events.csv").open("w", newline="") as fp:
        rows = csv.writer(fp)
        rows.writerow(["cloud", "law", "event", "clock", "unit", *headers("reading")])
        for cloud in clouds.CLOUDS:
            for law in NATIVE:
                mass = sum(m for _, m in cloud.cells(RESOLUTIONS[-1]))
                clearance = clouds.crossing_time(
                    mass, cloud.surface, clouds.MIRROR, law
                )
                rows.writerow(
                    [
                        cloud.name,
                        law,
                        "surface crosses mirror",
                        "dust",
                        "Rs/c",
                        *bounds(clearance),
                    ]
                )
                last = radar.echo_train(
                    cloud, law, RESOLUTIONS[-1], (radar.EMISSIONS[-1],)
                )[0]
                marker = clouds.crossing_time(mass, clouds.MARKER, clouds.STATION, law)
                rows.writerow(
                    [
                        cloud.name,
                        law,
                        "marker crosses station",
                        "falling relays",
                        "Rs/c",
                        *bounds(marker),
                    ]
                )
                rows.writerow(
                    [
                        cloud.name,
                        law,
                        "last echo returns",
                        "falling relays",
                        "Rs/c",
                        *bounds(last.return_time),
                    ]
                )
            front = (
                TICKS * I(1 - 1 / clouds.STATION).sqrt() * retarded.front_time(cloud)
            )
            rows.writerow(
                [
                    cloud.name,
                    "retarded",
                    "outgoing surface signal reaches station",
                    "station since marker",
                    "ticks",
                    *bounds(front),
                ]
            )
        rows.writerow(
            [
                "both",
                "smooth",
                "earliest central focusing limit across clouds",
                "dust",
                "Rs/c",
                *bounds(clouds.earliest_focus()),
            ]
        )


def diamond_records(out):
    with (out / "diamonds.csv").open("w", newline="") as fp:
        rows = csv.writer(fp)
        rows.writerow(
            [
                "law",
                "cells_per_side_or_ray",
                "past_Rs",
                "outward_corner_Rs",
                *headers(
                    "inward_corner_Rs",
                    "fourth_corner_Rs",
                    "vacuum_rule_Rs",
                    "fourth_minus_vacuum_rule_Rs",
                ),
            ]
        )
        center = (clouds.MIRROR + clouds.STATION) / 2
        coarse = diamonds.fourth_radius(1, center, clouds.MIRROR, clouds.STATION)
        for n in (1, 2, 4, 8):
            solved = diamonds.grid(1, n)
            assert solved.overlaps(coarse) and solved.high - solved.low < F(1, 10**11)
            rows.writerow(
                [
                    "smooth four-event mesh",
                    n,
                    center,
                    clouds.STATION,
                    *bounds(I(clouds.MIRROR)),
                    *bounds(solved),
                    *bounds(coarse),
                    *bounds(solved - coarse),
                ]
            )
        for enabled, name in ((False, "undisturbed rays"), (True, "retarded rays")):
            for n in (6, 12, 24, 48):
                inner, actual, predicted = retarded.four_event_check(enabled, n)
                diff = actual - predicted
                assert diff.high < 0 if enabled else diff.contains(0)
                rows.writerow(
                    [
                        name,
                        n,
                        clouds.MIRROR,
                        clouds.STATION,
                        *bounds(inner),
                        *bounds(actual),
                        *bounds(predicted),
                        *bounds(diff),
                    ]
                )


def matched_surface_records(out):
    uniform, dense = clouds.MATCHED_SURFACE
    ratio = clouds.surface_density_ratio(dense, retarded.TRIGGER)
    strength = ratio * retarded.STRENGTH
    gr = radar.reference_ticks("smooth")
    previous = {}
    with (out / "matched_surface.csv").open("w", newline="") as fp:
        rows = csv.writer(fp)
        rows.writerow(
            [
                "cells",
                "release_surface_Rs",
                "emission_tick",
                *headers(
                    "concentrated_density_ratio",
                    "gr_duration_ticks",
                    "smooth_concentrated_minus_uniform_ticks",
                    "constant_signal_common_duration_ticks",
                    "constant_signal_concentrated_minus_uniform_ticks",
                    "density_signal_uniform_duration_ticks",
                    "density_signal_concentrated_duration_ticks",
                    "density_signal_concentrated_minus_uniform_ticks",
                    "density_signal_concentrated_minus_gr_ticks",
                ),
            ]
        )
        for n in RESOLUTIONS:
            baseline = [
                radar.echo_train(cloud, "smooth", n) for cloud in clouds.MATCHED_SURFACE
            ]
            for j, tick in enumerate(radar.EMISSIONS):
                smooth = [train[j].duration for train in baseline]
                common = retarded.echo(uniform, tick, n)
                same_tag = retarded.echo(dense, tick, n)
                with_density = retarded.echo(dense, tick, n, strength)
                assert common.overlaps(same_tag) and all(t.overlaps(gr) for t in smooth)
                paired = with_density - common
                if tick in previous:
                    assert paired.overlaps(previous[tick])
                previous[tick] = paired
                if n == RESOLUTIONS[-1]:
                    assert with_density.high - with_density.low < F(1, 100000)
                    assert (with_density - gr).overlaps(
                        retarded.excess_bounds(dense, tick, 96, strength)
                    )
                    if tick >= 600:
                        assert paired.high < 0
                rows.writerow(
                    [
                        n,
                        dense.surface,
                        tick,
                        *bounds(ratio),
                        *bounds(gr),
                        *bounds(smooth[1] - smooth[0]),
                        *bounds(common),
                        *bounds(same_tag - common),
                        *bounds(common),
                        *bounds(with_density),
                        *bounds(paired),
                        *bounds(with_density - gr),
                    ]
                )


def write_records(out):
    out.mkdir(parents=True, exist_ok=True)
    echo_records(out)
    material_records(out)
    event_records(out)
    diamond_records(out)
    matched_surface_records(out)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True)
    write_records(parser.parse_args().out)
