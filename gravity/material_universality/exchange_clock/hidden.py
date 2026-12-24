"""An invariant internal preparation of real, reciprocal exchanges can carry a scalar phase."""

from fractions import Fraction as F
from itertools import product
from math import factorial

from quantum.electron_current.hajduch_electron_current import (
    ONE,
    add,
    conj,
    mul,
    norm,
    rotate_bond,
    scale,
)
from simulator.local import ZERO, rotation


def signs(index, sector):
    return (sector if index & 2 else 1) * (-sector if index & 1 else 1)


def closed_pulse(n, sector, duration):
    # Direction is initially |0>. The two independent dimers have X eigenvalues s,-s.
    state = [(F(signs(i, sector), 2), F(0)) if i < 4 else ZERO for i in range(8)]
    original = state.copy()
    # Rates in turns per time for the pulse calculation. The active mixing is arbitrary.
    for mask, frequency in ((4, F(1, 3) * n), (2, n), (1, 1)):
        angle = rotation(-frequency * duration, 36)
        for i in range(8):
            if not i & mask:
                rotate_bond(state, i, i | mask, ONE, angle)
    # Undo the known directional mixing to compare the common phase of the two channels.
    undo = rotation(-F(1, 3) * n * duration, 36)
    for i in range(4):
        rotate_bond(state, i, i | 4, ONE, conj(undo))
    amplitude = tuple(
        sum(v)
        for v in zip(
            *(mul(conj(a), b) for a, b in zip(original, state, strict=True)),
            strict=True,
        )
    )
    err = sum(
        norm(add(v, scale(mul(x, amplitude), -1)))
        for x, v in zip(original, state, strict=True)
    )
    return amplitude, err


def witness():
    n = F(13, 15)
    m = F(2)
    q = F(1, 10)
    H = [[F(0)] * 8 for _ in range(8)]
    for i in range(8):
        for mask, g in ((4, m * n), (2, q * n), (1, q)):
            H[i][i ^ mask] = g
    errors = []
    offsets = []
    factors = []

    def offset(sector, lapse):
        return sector * q * (lapse - 1)

    for s in (1, -1):
        load = [F(signs(i, s), 2) if i < 4 else F(0) for i in range(8)]
        image = [sum(w * x for w, x in zip(row, load, strict=True)) for row in H]
        errors.append(
            max(
                abs(v - m * n * load[i ^ 4] - offset(s, n) * load[i])
                for i, v in enumerate(image)
            )
        )
        offsets.append(offset(s, 1))
        factors.append((m * n + offset(s, n) - m) / (m * (n - 1)))
    # C = (-1)^(direction + spectator occupations) times complex conjugation.
    partner_overlap = sum(
        F(signs(i, 1) ** 2 * (-1) ** i.bit_count(), 4) for i in range(4)
    )
    fringes = []
    # Use 144 of 225 open ports for this interferometer, so both dimer
    # rotations end on exact quarter turns of the finite phase arithmetic.
    fringe_lapse = F(4, 5)
    for hold in (F(5, 4), F(5, 2)):
        overlap = ZERO
        for s in (1, -1):
            top, e1 = closed_pulse(1, s, hold)
            bottom, e2 = closed_pulse(fringe_lapse, s, hold)
            assert e1 == e2 == 0
            overlap = add(overlap, scale(mul(conj(top), bottom), F(1, 2)))
        fringes.append(overlap)
    return {
        "bipartite_violation": sum(
            bool(H[i][j])
            for i, j in product(range(8), repeat=2)
            if (i.bit_count() - j.bit_count()) % 2 == 0
        ),
        "diagonal_elements": sum(bool(H[i][i]) for i in range(8)),
        "projected_errors": errors,
        "reference_offsets": offsets,
        "release_factors": factors,
        "symmetry_partner_overlap": partner_overlap,
        "mixture_visibility_squared": norm(fringes[0]),
        "twice_hold_visibility_squared": norm(fringes[1]),
        "twice_hold_signed_fringe": fringes[1][0],
    }


RING = 4
PROBE_HOP = F(1, 4)
SOURCE_HOP = F(1, 3)
MASS = F(2)
CHARGE = F(1, 10)


def edges(x, y, bits):
    n = F(13, 15) if x == y else F(1)
    for dx in (-1, 1):
        yield ((x + dx) % RING, y, bits), PROBE_HOP
        yield (x, (y + dx) % RING, bits), SOURCE_HOP
    for mask, g in ((4, MASS * n), (2, CHARGE * n), (1, CHARGE)):
        yield (x, y, bits ^ mask), g


def ring_action(state, sector):
    result = []
    for x, y in product(range(RING), repeat=2):
        n = F(13, 15) if x == y else F(1)
        potential = MASS * n + sector * CHARGE * (n - 1)
        v = potential * state[RING * x + y]
        for step in (1, -1):
            v += (
                PROBE_HOP * state[RING * ((x + step) % RING) + y]
                + SOURCE_HOP * state[RING * x + (y + step) % RING]
            )
        result.append(v)
    return result


def evolve(sector, time=F(1, 4), order=22):
    initial = [F(i in (0, 1)) for i in range(RING**2)]  # norm squared two
    power = initial.copy()
    real = initial.copy()
    imag = [F(0)] * len(initial)
    for k in range(1, order + 1):
        power = [p * time / k for p in ring_action(power, sector)]
        part = imag if k % 2 else real
        sign = (-1) ** ((k + 1) // 2)
        for i, p in enumerate(power):
            part[i] += sign * p
    # Row-sum bound for this Hermitian H. The unitary integral remainder is
    # at most (time*bound)^(order+1)/(order+1)! for a normalized initial vector.
    bound = MASS + 2 * CHARGE + 2 * (PROBE_HOP + SOURCE_HOP)
    tail = (time * bound) ** (order + 1) / factorial(order + 1)

    def expectation(v):
        return sum(a * b for a, b in zip(v, ring_action(v, sector), strict=True)) / 2

    drift = abs(expectation(real) + expectation(imag) - expectation(initial))
    assert drift <= bound * tail * (2 + tail)
    p1 = sum(
        (r * r + i * i) / 2
        for j, (r, i) in enumerate(zip(real, imag, strict=True))
        if j % RING == 1
    )
    return p1, tail * (2 + tail), bound * tail * (2 + tail)


def closed_pair():
    # Include the positions of both the mobile source and the probe in H.
    states = list(product(range(RING), range(RING), range(8)))
    H = {j: dict(edges(*j)) for j in states}

    def shift(j):
        return (j[0] + 1) % RING, (j[1] + 1) % RING, j[2]

    asym = max(abs(v - H[k][j]) for j, row in H.items() for k, v in row.items())
    translation = max(
        abs(v - H[shift(j)][shift(k)]) for j, row in H.items() for k, v in row.items()
    )
    currents = []
    leak = F(0)
    errors = []
    arrivals = []
    energy_bounds = []
    prob_bounds = []
    for sector in (1, -1):
        initial = [F(i in (0, 1)) for i in range(RING**2)]
        psi = {
            (x, y, b): initial[RING * x + y] * signs(b, sector) for x, y, b in states
        }
        norm2 = sum(p * p for p in psi.values())
        hpsi = {j: sum(v * psi[k] for k, v in row.items()) for j, row in H.items()}
        reduced = ring_action(initial, sector)
        leak = max(
            leak,
            max(
                abs(hpsi[x, y, b] - reduced[RING * x + y] * signs(b, sector))
                for x, y, b in states
            ),
        )
        current_rate = (
            2
            * SOURCE_HOP
            * sum(
                hpsi[x, 1, b] * psi[x, 0, b] - psi[x, 1, b] * hpsi[x, 0, b]
                for x, b in product(range(RING), range(8))
            )
            / norm2
        )
        currents.append(current_rate)
        errors.append(current_rate - SOURCE_HOP * (reduced[1] - reduced[0]))
        p, e, en = evolve(sector)
        arrivals.append(p)
        prob_bounds.append(e)
        energy_bounds.append(en)
    return {
        "translation_error": translation,
        "hamiltonian_asymmetry": asym,
        "sector_leakage": leak,
        "current_projection_error": max(map(abs, errors)),
        "source_current_rate_contrast": currents[0] - currents[1],
        "source_current_rates": currents,
        "source_motion": min(
            abs(p - F(1, 2)) - e for p, e in zip(arrivals, prob_bounds, strict=True)
        ),
        "source_probability_contrast_lower": abs(arrivals[0] - arrivals[1])
        - sum(prob_bounds),
        "energy_error_bound": max(energy_bounds),
    }
