"""Candidate finite network gravity law with static and propagating scalar fields."""
from fractions import Fraction


def rational(value):
    if isinstance(value, float):
        raise TypeError("Use integers, decimal strings, or fractions.")
    return Fraction(value)


def network_data(sources, links, boundary):
    sources = [rational(s) for s in sources]
    nodes = range(len(sources))
    fixed = {i: rational(u) for i, u in boundary.items()}
    if not fixed or any(i not in nodes or u < 0 for i, u in fixed.items()):
        raise ValueError("Supply a nonnegative potential at a valid boundary site.")
    if any(s < 0 for s in sources) or any(sources[i] for i in fixed):
        raise ValueError("Supply nonnegative sources only at interior sites.")
    neighbors = [[] for _ in nodes]
    for a, b, weight in links:
        weight = rational(weight)
        if a not in nodes or b not in nodes or a == b or weight <= 0:
            raise ValueError("Each link must join distinct sites with positive weight.")
        neighbors[a].append((b, weight))
        neighbors[b].append((a, weight))
    return sources, neighbors, fixed


def potentials(sources, links, boundary):
    """Solve sum_j w_ij (u_i - u_j) = source_i at each interior site."""
    sources, neighbors, fixed = network_data(sources, links, boundary)
    free = [i for i in range(len(sources)) if i not in fixed]
    index = {node: k for k, node in enumerate(free)}
    rows = [[Fraction(0)] * len(free) + [sources[i]] for i in free]
    for i, row in zip(free, rows):
        for j, weight in neighbors[i]:
            row[index[i]] += weight
            if j in fixed:
                row[-1] += weight * fixed[j]
            else:
                row[index[j]] -= weight

    # The grounded network matrix is positive definite when each component
    # touches a boundary. Its elimination pivots are then strictly positive.
    for k, row in enumerate(rows):
        if row[k] == 0:
            raise ValueError("Every connected component needs a boundary site.")
        for other in rows[k + 1:]:
            multiplier = other[k] / row[k]
            if multiplier:
                for col in range(k, len(free) + 1):
                    other[col] -= multiplier * row[col]
    field = fixed.copy()
    for k in reversed(range(len(free))):
        row = rows[k]
        known = sum(row[j] * field[free[j]] for j in range(k + 1, len(free)))
        field[free[k]] = (row[-1] - known) / row[k]
    return tuple(field[i] for i in range(len(sources)))


def field_history(previous, current, sources, links, boundary, depth):
    """Yield successive finite message layers for a prescribed, fixed source."""
    sources, neighbors, fixed = network_data(sources, links, boundary)
    previous, current = tuple(map(rational, previous)), tuple(map(rational, current))
    if len(previous) != len(sources) or len(current) != len(sources):
        raise ValueError("Supply two complete initial field layers.")
    if any(current[i] != u or previous[i] != u for i, u in fixed.items()):
        raise ValueError("Initial layers must satisfy the boundary.")
    if not isinstance(depth, int) or depth < 0:
        raise ValueError("Supply a finite nonnegative integer message depth.")
    degrees = [sum(w for j, w in links_i) for links_i in neighbors]
    if any(degree == 0 and i not in fixed for i, degree in enumerate(degrees)):
        raise ValueError("Interior sites need a neighbour.")
    yield current
    for _ in range(depth):
        following = list(current)
        for i, links_i in enumerate(neighbors):
            if i in fixed:
                continue
            flux_in = sum(w*(current[j]-current[i]) for j, w in links_i)
            following[i] = 2*current[i] - previous[i] + (sources[i]+flux_in)/degrees[i]
        previous, current = current, tuple(following)
        yield current


def radial_protocol(radii, source, periods, quadratic_load=Fraction(1, 2),
                    outer_potential=0):
    """A pulse train sent outward and an echo recorded at the inner site."""
    r = list(map(rational, radii))
    if len(r) < 2 or r[0] <= 0 or any(a >= b for a, b in zip(r, r[1:])):
        raise ValueError("Use at least two positive, increasing radii.")
    if not isinstance(periods, int) or periods < 1:
        raise ValueError("Count a positive integer number of emitted periods.")
    lengths = [b-a for a, b in zip(r, r[1:])]
    links = [(i, i+1, r[i]*r[i+1]/length) for i, length in enumerate(lengths)]
    coefficient = rational(quadratic_load)
    if coefficient < 0:
        raise ValueError("Use a nonnegative quadratic load coefficient.")
    field = potentials([source] + [0]*(len(r)-1), links, {len(r)-1: outer_potential})
    cost = [1 + u + coefficient*u**2 for u in field]
    # All radial refinements lie between the endpoint optical costs.
    lower = 2 * sum(h*s**2 for h, s in zip(lengths, cost[1:])) / cost[0]
    upper = 2 * sum(h*s**2 for h, s in zip(lengths, cost)) / cost[0]
    return {
        "potential": field,
        "frequency_ratio": cost[-1] / cost[0],
        "received_phase": periods * cost[0] / cost[-1],
        "echo_phase": (lower + upper) / 2,
        "echo_refinement_bounds": (lower, upper),
    }


if __name__ == "__main__":
    sample = radial_protocol(range(1, 5), "0.1", 3200)
    assert sample["potential"] == (Fraction(3,40), Fraction(1,40), Fraction(1,120), 0)
    assert sample["received_phase"] == 3449
    assert radial_protocol(range(1, 5), "0.1", 3200, quadratic_load=0)["received_phase"] == 3440
    fine = radial_protocol([Fraction(i, 2) for i in range(2, 9)], "0.1", 3200)
    lo, hi = sample["echo_refinement_bounds"]
    fine_lo, fine_hi = fine["echo_refinement_bounds"]
    assert lo <= fine_lo <= fine["echo_phase"] <= fine_hi <= hi
    assert fine["frequency_ratio"] == sample["frequency_ratio"]
    # A source feeding two identical boundary channels divides its flux equally.
    assert potentials([1, 0, 0], [(0, 1, 2), (0, 2, 2)], {1: 0, 2: 0}) == (
        Fraction(1, 4), 0, 0)
    for name, value in sample.items():
        print(f"{name}: {value}")
    # A separate GR benchmark at matched circumferential radii, in mass-length units.
    strong = radial_protocol([2, 4], 1, 52, outer_potential="0.25")
    radii = [r*(1 + u + u**2/2) for r, u in zip((2, 4), strong["potential"])]
    gr_squared = (1 - 2/radii[0]) / (1 - 2/radii[1])
    assert radii == [Fraction(13, 4), Fraction(41, 8)]
    assert strong["frequency_ratio"] == Fraction(41, 52)
    assert gr_squared == Fraction(41, 65)
    print("Strong-field squared frequency ratio, candidate:", strong["frequency_ratio"]**2)
    print("Strong-field squared frequency ratio, GR:", gr_squared)
    links = [(i, i+1, 1) for i in range(5)]
    ends = {0: 0, 5: 0}
    initial = potentials([0, 1, 0, 0, 0, 0], links, ends)
    shifted = [0, 0, 1, 0, 0, 0]
    detector = [layer[4] for layer in field_history(initial, initial, shifted, links, ends, 3)]
    assert detector == [Fraction(1, 5)]*3 + [Fraction(13, 40)]
    print("Field at site 4 after moving the source one link:", detector)
