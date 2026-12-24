"""A material shear oscillator on each plane of a periodic weak geometry."""

from fractions import Fraction
import numpy as np
from gravity.spatial_cell_test.cell import CellAdvance
from gravity.vacuum_wave.mesh import Patch
from .symbol import MASKS, edge_gauge


def shear():
    # The diagonal minus the two sides gives twice the in-plane metric shear.
    return np.array([-1, -1, 1, 0, 0, 0], dtype=float)


def conservation_test(tilt):
    gauge = edge_gauge(tilt)

    def divergence(weights):
        # z phase -1, exact for this negative control. For the tangential load
        # each individual translation in z is zero, for every z and time phase.
        return [
            sum(
                weight
                * ((-1) ** gauge[MASKS.index(mask)][0][2] - 1)
                * gauge[MASKS.index(mask)][1][j]
                for mask, weight in weights.items()
            )
            for j in range(4)
        ]

    good = divergence({2: -1, 4: -1, 6: 1})
    broken = divergence({2: -1, 4: -1, 6: 1, 8: 1})
    return dict(
        ward_residual=float(max(map(abs, good))),
        broken_residual=float(max(map(abs, broken))),
    )


def evolve(tilt, cells):
    h = 1 / cells
    step = CellAdvance(Patch(tilt, time_scale=Fraction(1, 2)), (0, 0, 2 * np.pi * h))
    slab = step.slab
    # Generalized force on the field from -K (s-e.b)^2/2 in the material action.
    # The material mass and the stiffness are expressed in the slab action units.
    e = shear()
    mass, spring = 2.0, 0.7
    fixed = {MASKS.index(m) - 6 for m in (1, 3, 5, 9)}
    free = [j for j in range(14) if j not in fixed]
    inverse = np.linalg.pinv(slab[:14, 6:][:, free], rcond=1e-11)
    aux = [MASKS.index(m) for m in (7, 11, 13, 15)]
    ends = [*range(6), *range(14, 20)]
    reduced = slab[np.ix_(ends, ends)] - slab[np.ix_(ends, aux)] @ np.linalg.solve(
        slab[np.ix_(aux, aux)], slab[np.ix_(aux, ends)]
    )
    B, D = reduced[:6, 6:], reduced[:6, :6] + reduced[6:, 6:]

    def energy(b, t):
        return -(np.vdot(b, B @ b) + np.vdot(t, B @ t) + np.vdot(t, D @ b)).real / (
            2 * h * h
        )

    state = np.zeros(20, complex)
    s_prev = s_now = 1.0 + 0j
    max_join = max_constraint = field_work = body_work = 0.0
    potential_change = 0.0
    max_strain = 0.0
    for _ in range(cells):  # fixed interval of one logical time unit
        u_prev, u_now = e @ state[:6], e @ state[14:]
        mismatch = s_now - u_now
        force = spring * mismatch
        # EL of the positive kinetic material action has sign -M times acceleration.
        s_next = 2 * s_now - s_prev - h * h * force / mass
        source = -h * h * force * e
        rhs = np.r_[source, np.zeros(8)] - slab[:14, :6] @ state[14:]
        rhs[:6] -= slab[14:] @ state
        new = np.zeros(14, complex)
        new[free] = inverse @ rhs
        after = np.r_[state[14:], new]
        u_next = e @ after[14:]
        max_join = max(
            max_join, float(max(abs(slab[14:] @ state + slab[:6] @ after - source)))
        )
        max_constraint = max(max_constraint, float(max(abs(slab[6:14] @ after))))
        field_work += float(np.real(np.conj(force) * (u_next - u_prev)) / 2)
        body_work -= float(np.real(np.conj(force) * (s_next - s_prev)) / 2)
        potential_change += (
            spring
            / 2
            * float(
                np.real(np.conj(mismatch) * ((s_next - u_next) - (s_prev - u_prev)))
            )
        )
        max_strain = max(max_strain, abs(u_next))
        state, s_prev, s_now = after, s_now, s_next
    field_change = float(energy(state[:6], state[14:]))
    kinetic_change = float(mass / 2 * abs((s_now - s_prev) / h) ** 2)
    return dict(
        tilt=tilt,
        cells=cells,
        field_energy_change=field_change,
        field_work_error=abs(field_change - field_work),
        material_work_error=abs(kinetic_change - body_work),
        constraint=max_constraint,
        join=max_join,
        field_work=field_work,
        material_work=body_work,
        potential_change=potential_change,
        work_residual=abs(field_work + body_work + potential_change),
        shear=float(max_strain),
    )


if __name__ == "__main__":
    import json

    print(
        json.dumps(
            [
                evolve(t, n) | conservation_test(t)
                for t in (1, -1)
                for n in (16, 32, 64)
            ],
            indent=2,
        )
    )
