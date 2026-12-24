"""Reproduce the finite readouts, their limiting bounds, and the two shadow comparisons."""

import argparse
import csv
from fractions import Fraction as F
from pathlib import Path

from gravity.spherical_collapse.exterior import diamonds, radar
from gravity.spherical_collapse.exterior.interval import I
from gravity.spherical_collapse.records import decimal, endpoints

from . import bands, contacts, ordering, rays, shadow

DATA = Path(__file__).with_name("data")


def bounds(x):
    return endpoints((x.low, x.high), 12)


def headers(*names):
    return [f"{name}_{side}" for name in names for side in ("low", "high")]


def radial_error(radial_cells, slots):
    """Uniform bound in a<=r<=b on a complete finite radial path with fixed endpoints."""
    r = rays.MIRROR
    h = F(1, radial_cells)
    span = rays.STATION - r
    k = (1 / F(6) + 1 / (8 * r)) / (r - 1) ** 3
    error = span * h * h * k
    if slots:
        openness = 1 - 1 / r - F(1, 2 * slots)
        if openness <= 0:
            raise ValueError("The chosen slot register can close this annulus.")
        error += span / (2 * slots * openness**2)
    return error


def write_records(out):
    out.mkdir(parents=True, exist_ok=True)
    prepared, history = ordering.prepare(contacts.GROUPED)
    gr_radius = diamonds.fourth_radius(1, rays.PAST, rays.MIRROR, rays.STATION)
    gr_echo = radar.reference_ticks("smooth")
    models = {
        "prepared": prepared,
        "grouped": contacts.GROUPED,
        "all_fixed": contacts.FIXED,
    }
    with (out / "limits.csv").open("w", newline="") as fp:
        t = csv.writer(fp)
        t.writerow(
            [
                "ring",
                "integration_panels",
                *headers("radius_Rs", "radius_minus_gr_Rs", "ticks", "ticks_minus_gr"),
            ]
        )
        for name, cycle in models.items():
            prior = None
            for n in (32, 64, 128, 256):
                result = rays.limiting_record(cycle, n)
                if prior:
                    assert prior.crossing.overlaps(
                        result.crossing
                    ) and prior.echo.overlaps(result.echo)
                t.writerow(
                    [
                        name,
                        n,
                        *bounds(result.crossing),
                        *bounds(result.crossing - gr_radius),
                        *bounds(result.echo),
                        *bounds(result.echo - gr_echo),
                    ]
                )
                prior = result
            if name == "prepared":
                assert prior.crossing.overlaps(gr_radius) and prior.echo.overlaps(
                    gr_echo
                )
            assert prior.crossing.high - prior.crossing.low < F(1, 10**7)
    with (out / "finite.csv").open("w", newline="") as fp:
        t = csv.writer(fp)
        t.writerow(
            [
                "ring",
                "shells_per_Rs",
                "probe_slots",
                *headers("area_order_reversal_Rs", "echo_ticks"),
                "alternating_endpoint_error_Rs_upper",
            ]
        )
        for name in ("prepared", "grouped"):
            for n in (200, 1000, 4000, 20000, 100000):
                for slots in (None, 20 * n):
                    finite = rays.finite_record(models[name], n, slots)
                    margin = 1 / F(n) + 4 * radial_error(n, slots)
                    if name == "prepared":
                        assert (
                            finite.crossing.high - gr_radius.low < margin
                            and gr_radius.high - finite.crossing.low < margin
                        )
                    t.writerow(
                        [
                            name,
                            n,
                            slots or "exact fractions",
                            *bounds(finite.crossing),
                            *bounds(finite.echo),
                            decimal(margin, 12, True) if name == "prepared" else "",
                        ]
                    )
    with (out / "preparation.csv").open("w", newline="") as fp:
        t = csv.writer(fp)
        t.writerow(
            [
                "step",
                "angular_roles",
                "saved_moves",
                "fraction_fixed_fixed",
                "fraction_mixed",
                "fraction_gated_gated",
            ]
        )
        state = contacts.GROUPED
        for i in range(len(history) + 1):
            moves = history[i] if i < len(history) else ()
            t.writerow(
                [
                    i,
                    "".join(map(str, state)),
                    "".join(map(str, moves)),
                    *contacts.edge_histogram(state),
                ]
            )
            if moves:
                state = ordering.undo(state, moves)
    with (out / "load.csv").open("w", newline="") as fp:
        t = csv.writer(fp)
        t.writerow(
            [
                "sweeps",
                "shell",
                "stationary_load",
                "load_low",
                "load_high",
                "stationary_minus_load_upper",
            ]
        )
        state = [F(0)] * 7
        exact = contacts.vacuum_loads(3, 9, 2)
        for k in range(1025):
            if k in (0, 1, 6, 7, 32, 128, 256, 512, 1024):
                for j, (p, steady) in enumerate(zip(state, exact, strict=True), 3):
                    assert 0 <= p <= steady
                    t.writerow(
                        [
                            k,
                            j,
                            steady,
                            *endpoints((p, p), 12),
                            decimal(steady - p, 12, True),
                        ]
                    )
            if k < 1024:
                state = contacts.load_step(3, state, 2)
    with (
        (DATA / "sgra.csv").open() as source,
        (out / "shadow.csv").open("w", newline="") as fp,
    ):
        measured = list(csv.DictReader(source))
        t = csv.writer(fp)
        t.writerow(
            [
                "ring",
                "mass_distance_prior",
                "measured_delta",
                "credible68_low",
                "credible68_high",
                *headers(
                    "orbit_label_Rs",
                    "orbit_area_radius_Rs",
                    "critical_impact_Rs",
                    "predicted_delta",
                    "minus_measured",
                    "gr_minus_measured",
                    "minus_gr",
                ),
                "inside_credible68",
            ]
        )
        for name, cycle, curve in (
            ("prepared_timed", prepared, shadow.critical_curve),
            ("prepared_continuous", prepared, bands.critical_curve),
            ("grouped_timed", contacts.GROUPED, shadow.critical_curve),
            ("grouped_continuous", contacts.GROUPED, bands.critical_curve),
            ("both_gated_timed", contacts.DOUBLE, shadow.critical_curve),
        ):
            label, area, impact, delta = curve(cycle)
            for r in measured:
                obs = F(r["delta"])
                inside = (
                    F(r["credible68_low"])
                    <= delta.low
                    <= delta.high
                    <= F(r["credible68_high"])
                )
                t.writerow(
                    [
                        name,
                        *r.values(),
                        *bounds(label),
                        *bounds(area),
                        *bounds(impact),
                        *bounds(delta),
                        *bounds(delta - obs),
                        *bounds(I(-obs)),
                        *bounds(delta),
                        inside,
                    ]
                )
    with (out / "ordering_bounds.csv").open("w", newline="") as fp:
        t = csv.writer(fp)
        t.writerow(
            [
                "mass_distance_prior",
                "upper_delta",
                *headers("maximum_fraction_fixed_fixed"),
            ]
        )
        for r in measured:
            t.writerow(
                [
                    r["prior"],
                    r["credible68_high"],
                    *bounds(shadow.max_same_pair_weight(F(r["credible68_high"]))),
                ]
            )
    with (out / "geometry.csv").open("w", newline="") as fp:
        t = csv.writer(fp)
        t.writerow(
            [
                "ring",
                "source_mass_units",
                "shell_label_Rs",
                *headers(
                    "timed_area_radius_Rs",
                    "timed_geometric_mass_units",
                    "continuous_area_radius_infimum_Rs",
                ),
            ]
        )
        r = rays.STATION
        for name, cycle in (("prepared", prepared), ("grouped", contacts.GROUPED)):
            area = contacts.area_radius(r, rays.rate(r), contacts.edge_histogram(cycle))
            t.writerow(
                [
                    name,
                    1,
                    r,
                    *bounds(area),
                    *bounds(contacts.geometric_mass(r, cycle)),
                    *bounds(bands.area_radius_infimum(cycle)),
                ]
            )
    with (out / "bands.csv").open("w", newline="") as fp:
        t = csv.writer(fp)
        t.writerow(
            [
                "ring",
                "local_clock_rate",
                "tan_half_phase_offset",
                *headers(
                    "speed_over_flat", "finite_secant_over_flat", "secant_minus_limit"
                ),
            ]
        )
        for name, cycle in (
            ("prepared", prepared),
            ("grouped", contacts.GROUPED),
            ("radial", contacts.DOUBLE * 4),
        ):
            f = F(3, 5)
            exact = bands.speed(cycle, f)
            for q in (F(1, 100), F(1, 1000), F(1, 10000)):
                secant = bands.secant(cycle, f, q)
                t.writerow(
                    [
                        name,
                        f,
                        q,
                        *bounds(exact),
                        *bounds(secant),
                        *bounds(secant - exact),
                    ]
                )
    with (out / "wave_transfer.csv").open("w", newline="") as fp:
        t = csv.writer(fp)
        t.writerow(
            [
                "radial_pairs",
                "frequency_over_c_per_Rs",
                "max_entry_error_upper",
                "operator_norm_error_upper",
            ]
        )
        for k in (1, 2, 3):
            for pairs in (8, 32, 128, 512):
                actual, bound = bands.radial_phase_check(pairs, k)
                assert actual < bound
                t.writerow(
                    [pairs, k, decimal(actual, 12, True), decimal(bound, 12, True)]
                )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True)
    write_records(parser.parse_args().out)
