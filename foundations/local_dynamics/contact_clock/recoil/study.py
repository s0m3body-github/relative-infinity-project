"""Reproduce the moving-source calculations and the finite work enclosures."""

import json
from fractions import Fraction as Q
from foundations.finite_math.relative_infinity_toolkit_v02 import log_interval
from ..study import endpoints
from ..shell_body import lunar_fall
from . import echo, packet, flight
from .pair import weight, current_strength
from .records import gyro_report, node_report, ranging_day


def run():
    velocity = (Q(3, 5), 0, 0)
    root = (0, 0, 0)
    readings = {}
    for branch in ("relative", "external"):
        reading = echo.experiment(velocity, branch)
        readings[branch] = dict(
            current_strength=str(current_strength(branch)),
            rest_vs_moving_weight=str(weight(root, velocity, branch)),
            comoving_weight=str(weight(velocity, velocity, branch)),
            empty_round_trip=str(reading["empty_clock"]),
            held_coefficient=endpoints(reading["held"]),
            released_coefficient=endpoints(reading["clock"]),
            release_minus_held=str(reading["release_minus_held"]),
            impulses_at_reception=[str(x) for x in reading["impulses"]],
            force_bands_radius_3=[
                str(x)
                for x in echo.interface_force(velocity, branch, 3, bands=(5, 7, 8, 11))
            ],
        )
    clouds = [
        (2, (Q(1, 10), 0, 0)),
        (1, (0, Q(-1, 15), Q(1, 24))),
        (5, (0, 0, Q(1, 10))),
    ]
    probe = (Q(1, 5), 0, 0)
    packed, total = packet.encode(clouds)
    exact = sum(w * weight(v, probe) for w, v in clouds) / total

    sources = [(7, (-1, 0, 0), root)]
    path = flight.record(sources, root, probe, 1, 1)
    code = flight.final_code(sources, root, probe, 1, 1)
    logarithm = log_interval(Q(6, 5), Q(1, 10**18))
    exact_mean = tuple(Q(65, 12) * logarithm[k] for k in ("low", "high"))
    parallel, transverse = flight.static_symmetric_pair(Q(3, 4))
    return dict(
        approximation="Coefficients at zero source strength; clock and echo in empty light-length units.",
        release_test=readings,
        single_event=dict(
            source_weight=str(total),
            bytes_hex=packed.hex(),
            probe_beta=[str(v) for v in probe],
            exact_work=str(exact),
            decoded_work=str(packet.read(packed, probe)),
            additive_error_bound=str(packet.bound()),
            rank=packet.rank_witness(),
            positive_scalar_gram_determinant=str(1 - weight(root, velocity) ** 2),
            unresolved_direction_difference="1/1188",
        ),
        finite_flight=dict(
            duration_over_clearance="1",
            samples=len(path) // 5,
            bytes=len(path),
            mean_exact=endpoints(exact_mean),
            mean_decoded=float(flight.average(path, probe)),
            additive_error_bound=str(flight.error_bound(1, 1)),
            final_reading=dict(
                index=code,
                bits=7,
                decoded=str(flight.final_read(code)),
                additive_error_bound=str(flight.final_error(1, 1)),
                integrator_midpoints=256,
                distinguishable_preparations=65,
            ),
            equal_initial_strength_counterexample=[
                str(parallel),
                endpoints(transverse),
            ],
        ),
        differential_fall=lunar_fall()["moving_contact"],
        gyroscope=gyro_report(),
        satellite_nodes=node_report(),
        primary_ranging_control=ranging_day(),
    )


if __name__ == "__main__":
    print(json.dumps(run(), indent=2, allow_nan=False))
