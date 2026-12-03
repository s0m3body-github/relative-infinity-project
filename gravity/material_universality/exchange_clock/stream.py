"""Advance the two material amplitudes at each site of a finite ring."""

from fractions import Fraction as F

from quantum.electron_current.hajduch_electron_current import (
    ONE,
    add,
    conj,
    norm,
    rotate_bond,
    scale,
)
from simulator.local import ZERO, rotation


def step(amplitudes, contacts, reverse=False):
    sites = len(contacts)
    if sites < 2 or len(amplitudes) != 2 * sites:
        raise ValueError("Each optical site carries one right and one left amplitude")
    values = list(amplitudes)
    direction = -1 if reverse else 1
    if not reverse:
        for j, angle in enumerate(contacts):
            rotate_bond(values, 2 * j, 2 * j + 1, ONE, angle)
    streamed = [ZERO] * len(values)
    for j in range(sites):
        streamed[2 * ((j + direction) % sites)] = values[2 * j]
        streamed[2 * ((j - direction) % sites) + 1] = values[2 * j + 1]
    if reverse:
        for j, angle in enumerate(contacts):
            rotate_bond(streamed, 2 * j, 2 * j + 1, ONE, conj(angle))
    return streamed


def stream_check():
    angle = rotation(-F(1, 16), 40)
    errors = []
    for momentum in (F(0), F(1, 4)):
        initial = [
            v for j in range(4) for v in (scale(rotation(j * momentum), F(1, 2)), ZERO)
        ]
        once = step(initial, [angle] * 4)
        twice = step(once, [angle] * 4)
        trace = 2 * angle[0] * rotation(momentum)[0]
        errors.append(
            sum(
                norm(add(add(last, first), scale(mid, -trace)))
                for first, mid, last in zip(initial, once, twice, strict=True)
            )
        )
    initial = [(F(3, 5), 0), (F(4, 5), 0)] + [ZERO] * 14
    # Site zero is at an interface. The left arm immediately enters the lower lapse.
    contacts = [angle] * 4 + [rotation(-F(13, 15 * 16), 40)] * 4
    massive = step(step(initial, contacts), contacts)
    massless = step(step(initial, [ONE] * 8), [ONE] * 8)
    returned = step(step(massive, contacts, reverse=True), contacts, reverse=True)
    return {
        "fourier_recurrence_errors": errors,
        "massive_norm": sum(map(norm, massive)),
        "outside_two_tick_light_cone": sum(
            norm(v) for i, v in enumerate(massive) if min(i // 2, 8 - i // 2) > 2
        ),
        "massless_first_arrivals": [
            j for j in range(8) if norm(massless[2 * j]) + norm(massless[2 * j + 1])
        ],
        "massive_return_probability": norm(massive[0]) + norm(massive[1]),
        "reversal_error": sum(
            norm(add(a, scale(b, -1))) for a, b in zip(initial, returned, strict=True)
        ),
    }
