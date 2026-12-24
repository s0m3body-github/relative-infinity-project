"""Exact composition test for a universal scalar function of local rest energy."""

from flint import fmpq_mat as Mat


def check():
    # Each subsystem has equally spaced rest levels 0..4. Shared totals span 0..8.
    constraints = []
    for i in range(4):
        for spectator in range(5):
            r = [0] * 9
            r[i + spectator + 1] += 1
            r[i + spectator] -= 1
            r[i + 1] -= 1
            r[i] += 1
            constraints.append(r)
    m = Mat(constraints)
    identity = Mat(9, 1, list(range(9)))
    offset = Mat(9, 1, [1] * 9)
    assert m.rank() == 7 and m * identity == m * offset == Mat(20, 1)
    squares = Mat(9, 1, [i * i for i in range(9)])
    residual = m * squares
    assert residual[1, 0] == 2

    return {
        "levels": 9,
        "constraints": 20,
        "rank": 7,
        "nullity": 2,
        "nonlinear_spectator_gap_change_units": 2,
    }
