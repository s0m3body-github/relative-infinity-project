"""Reconstruct a unit-normal clock from past proper times on two static flat cells."""

from fractions import Fraction as F

from gravity.static_fields.compare_static_gravity import root_bounds
from gravity.static_fields.finite_gravity import rational

from .controller import mass_at_norm


def direction_certificate(tolerance):
    """Uniform one-unit clock error for rational timelike links in a flat 1+1 patch."""
    tol = rational(tolerance)
    if tol <= 0:
        raise ValueError("A positive clock tolerance is required")
    low, high = F(1, 2), F(2)
    divisions = 1
    step = high - low
    while step**2 / (8 * low**2) > tol:
        divisions *= 2
        step /= 2
    grid = [low + i * step for i in range(divisions + 1)]
    # This independent timelike initial gradient lies between the dyadic grid points.
    target = F(7, 9)

    def tangent(s):
        return (s + 1 / s) / 2, (s - 1 / s) / 2

    gamma, p = tangent(target)
    rates = [gamma * g - p * v for g, v in map(tangent, grid)]
    analytic = min((s - target) ** 2 / (2 * s * target) for s in grid)

    def evolve(depth):
        h = F(1, depth)
        error = F(0)
        for _ in range(depth):
            # Translation symmetry gives the same previous error at every parent.
            error = max(error + h * (1 - rate) for rate in rates)
        return -error

    return {
        "tolerance": tol,
        "directions": len(grid),
        "spacing": step,
        "one_unit_deficit": analytic,
        "one_unit_bound": step**2 / (8 * low**2),
        "eight_step_deficit": evolve(8),
        "thirty_two_step_deficit": evolve(32),
    }


def clock_paths():
    lapses = (F(1), F(15, 13))
    energy = F(5, 4)
    slopes = (F(3, 4), F(5, 12))
    interface = F(1, 8)

    def time(t, x):
        return (
            energy * t
            + slopes[0] * min(x, interface)
            + slopes[1] * max(F(0), x - interface)
        )

    unit_norms = [(energy / n) ** 2 - k**2 for n, k in zip(lapses, slopes, strict=True)]
    momenta = (
        (F(1), 0),
        (F(5, 4), F(3, 4)),
        (F(5, 4), -F(3, 4)),
        (F(13, 12), F(5, 12)),
        (F(13, 12), -F(5, 12)),
    )
    duration = F(1, 20)
    errors = []
    counts = []
    margins = []
    for cell, n in enumerate(lapses):
        x = F(1 + 2 * cell, 16)
        candidates = []
        for gamma, p in momenta:
            assert gamma * gamma - p * p == 1
            start_x = x - duration * p
            assert (start_x < interface) == (cell == 0)
            candidates.append(time(1 - duration * gamma / n, start_x) + duration)
        best = max(candidates)
        errors.append(best - time(1, x))
        counts.append(candidates.count(best))
        margins.append(best - max(v for v in candidates if v < best))

    # A and B have identical endpoints. Each crosses the two cells with speed 1/2.
    # A transfers early then waits upstairs. B waits downstairs then transfers.
    d, t = F(1, 2), F(3, 4)
    length = 2 * interface
    charge = F(1, 10)
    vertices = ((0, 0), (d, length), (t, 0), (t + d, length))
    edges = ((0, 1), (1, 3), (0, 2), (2, 3))
    proper = []
    stationary = []
    for a, b in edges:
        ta, xa = vertices[a]
        tb, xb = vertices[b]
        assert abs(xb - xa) < min(lapses) * (tb - ta)
        proper.append(charge * (time(tb, xb) - time(ta, xa)))
        n = (lapses[0] if xa == 0 else lapses[1]) if xa == xb else sum(lapses) / 2
        stationary.append(charge * n * (tb - ta))

    def cycle(form):
        return form[0] + form[1] - form[2] - form[3]

    def reconstruction_error(form):
        potential = {0: F(0)}
        for (u, v), value in zip(edges[:3], form[:3], strict=True):
            potential[v] = potential[u] + value
        return max(
            abs(value - potential[v] + potential[u])
            for (u, v), value in zip(edges, form, strict=True)
        )

    # The positive proper rates are exactly one, as certified by the norms above.
    assert unit_norms == [1, 1]
    mass_difference = mass_at_norm(2, charge, unit_norms[1], 1) - mass_at_norm(
        2, charge, unit_norms[0], 1
    )
    return {
        "unit_norms": unit_norms,
        "clock_update_errors": errors,
        "maximizing_choices": counts,
        "next_path_deficits": margins,
        "proper_clock_mass_change": mass_difference,
        "proper_clock_edges": proper,
        "stationary_clock_edges": stationary,
        "proper_clock_loop": cycle(proper),
        "stationary_clock_loop": cycle(stationary),
        "edge_reconstruction_error": reconstruction_error(proper),
        "edge_reconstruction_error_stationary": reconstruction_error(stationary),
    }


def flight():
    """Release two masses and light at the same upper event. Read one receiver clock."""
    lapses = (F(15, 13), F(1))
    length = F(1, 8)
    gamma = F(13, 12)
    initial_speed = -F(5, 13)
    assert gamma**2 * (1 - initial_speed**2) == 1
    paths = []
    for mass in (F(2), F(3)):
        energy = mass * lapses[0] * gamma
        path = []
        for n in lapses:
            local_energy = energy / n
            p_squared = local_energy**2 - mass**2
            p, upper = root_bounds(p_squared, p_squared.denominator)
            assert p == upper
            proper = mass * length / p
            dt = proper * energy / (mass * n**2)
            path.append((dt, proper, -p / local_energy))
        paths.append(path)
    times = tuple(sum(r[0] for r in path) for path in paths)
    light = sum(length / n for n in lapses)
    first = paths[0]
    return {
        "flight_times": times,
        "light_time": light,
        "receiver_delays": tuple((t - light) * lapses[1] for t in times),
        "signed_local_speeds": tuple(row[2] for row in first),
        "onboard_proper_time": sum(row[1] for row in first),
        "crossing_time_variation": sum(
            sign * n**2 * dt / proper
            for sign, n, (dt, proper, _) in zip((1, -1), lapses, first, strict=True)
        ),
        "proper_time_second_variation": -sum(
            n**2 * length**2 / proper**3
            for n, (_, proper, _) in zip(lapses, first, strict=True)
        ),
    }
