"""A mobile source and two probes coupled to a nearest-neighbor scalar, at Newtonian order."""

from fractions import Fraction as F

# In the example the first two masses share a cell and the third is the source.
MASSES = (F(2), F(3), F(5))
CHARGES = (F(1, 10), F(0), F(1))
INITIAL = (F(1, 2), F(1, 2), F(5, 2))
LENGTH = 4


def deposit(positions):
    weights = [F(0)] * (LENGTH + 1)
    for x, q in zip(positions, CHARGES, strict=True):
        cell = int(x)
        if not 0 <= x < LENGTH:
            raise ValueError("A particle left the scalar domain")
        weights[cell] += q * (1 - (x - cell))
        weights[cell + 1] += q * (x - cell)
    return weights


def interpolate(field, x):
    i = int(x)
    return field[i] + (x - i) * (field[i + 1] - field[i])


def acceleration(positions, field):
    # Both terms are derivatives of the same interaction q times interpolated field.
    source = deposit(positions)
    field_acc = (
        F(0),
        *(
            field[j - 1] - 2 * field[j] + field[j + 1] - source[j]
            for j in range(1, LENGTH)
        ),
        F(0),
    )
    matter_acc = tuple(
        -q * (field[int(x) + 1] - field[int(x)]) / m
        for x, q, m in zip(positions, CHARGES, MASSES, strict=True)
    )
    return matter_acc, field_acc


def half_energy(before, after, dt):
    # A quadratic potential has an exact time-symmetric bilinear potential energy
    # for the explicit centered update as long as each body stays on the same cell.
    x, u = before
    y, v = after
    kinetic = sum(m * (b - a) ** 2 for m, a, b in zip(MASSES, x, y, strict=True))
    kinetic += sum((b - a) ** 2 for a, b in zip(u, v, strict=True))
    spring = sum((u[i + 1] - u[i]) * (v[i + 1] - v[i]) for i in range(LENGTH)) / 2
    interaction = sum(
        q * (interpolate(u, b) + interpolate(v, a)) / 2
        for q, a, b in zip(CHARGES, x, y, strict=True)
    )
    return kinetic / (2 * dt**2) + spring + interaction


def first_signal_tick():
    # A compact perturbation at site 1 first reaches site 4 after three ticks.
    dt = F(1, 8)
    old = (0, 0, 0, 0, 0, 0)
    current = (0, 1, 0, 0, 0, 0)
    for step in range(1, 5):
        future = (
            0,
            *(
                2 * current[j]
                - old[j]
                + dt**2 * (current[j - 1] - 2 * current[j] + current[j + 1])
                for j in range(1, 5)
            ),
            0,
        )
        if future[4]:
            return step
        old, current = current, future
    raise ArithmeticError("The scalar pulse failed to reach the receiver")


def chain(steps=12):
    charge = deposit(INITIAL)
    # Inverse of the Dirichlet second difference, with zero field at the end walls.
    field = tuple(
        -sum(
            F(min(j, k) * (LENGTH - max(j, k)), LENGTH) * charge[k]
            for k in range(1, LENGTH)
        )
        for j in range(LENGTH + 1)
    )
    old = current = (INITIAL, field)
    dt = F(1, 8)
    a, field_acc = acceleration(*current)
    assert not any(field_acc)
    energies = [half_energy(old, current, dt)]
    largest_field_change = F(0)
    for _ in range(steps):
        increments = acceleration(*current)
        future = tuple(
            tuple(2 * y - x + dt**2 * z for x, y, z in zip(p, n, delta, strict=True))
            for p, n, delta in zip(old, current, increments, strict=True)
        )
        if tuple(map(int, future[0])) != tuple(map(int, INITIAL)):
            raise ValueError("The fixed-cell quadratic fixture reached a cell crossing")
        energies.append(half_energy(current, future, dt))
        largest_field_change = max(
            largest_field_change,
            *(abs(x - y) for x, y in zip(future[1], field, strict=True)),
        )
        old, current = current, future

    def read_gap(x, values):
        shifted_mass = MASSES[0] + CHARGES[0] * interpolate(values, x)
        excited = MASSES[0] + F(1, 5) + CHARGES[0] * interpolate(values, x)
        return excited - shifted_mass

    return {
        "initial_field": field,
        "extra_accelerations": a,
        "energy_initial_half_step": energies[0],
        "energy_drift": max(energies) - min(energies),
        "field_change": largest_field_change,
        "source_displacement": abs(current[0][-1] - INITIAL[-1]),
        "steps": steps,
        "proper_gap_change": read_gap(current[0][0], current[1])
        - read_gap(INITIAL[0], field),
        "first_signal_tick": first_signal_tick(),
    }
