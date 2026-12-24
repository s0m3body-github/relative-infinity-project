"""A positive quadratic electron coupling and the energy stored in a massive scalar."""

from math import ceil, cos, exp, log, log1p, sin, sqrt
from typing import NamedTuple

from gravity.static_fields.finite_gravity import rational
from simulator.local import pi_interval

from ..scalar.dynamics import ABSORBER_Z, INITIAL_TEMPERATURE, TCMB

# Bagdonaite et al., J1443+2724, representative redshift of the molecular components.
HYDROGEN_Z = 4.224
MPC_M = 3.085677581491367e22
HBAR_EV_S = 6.58211956951e-16
YEAR_S = 31557600.0


def phase_cell_error(peak_drift, peak_mass_excess, sectors):
    """Bounds on worst clock error for equal sectors of the physical half-cycle."""
    D, A = map(rational, (peak_drift, peak_mass_excess))
    if min(D, A) < 0 or not isinstance(sectors, int) or sectors < 4:
        raise ValueError(
            "Use nonnegative amplitudes and at least four equal phase sectors."
        )
    lo, hi = pi_interval(40)
    # A sector containing a zero has at least this half-range for any angular offset.
    # sin(u) >= u-u^3/6 on [0,pi/2]. The mass-dependent denominator is <= 1+A.
    sine_lower = 2 * lo / sectors - (2 * hi / sectors) ** 3 / 6
    witness = D * sine_lower / (2 * (1 + A))
    # The derivative in phase has magnitude <= D(2+A). Use the sector midpoint.
    uniform = D * (2 + A) * hi / (2 * sectors)
    return witness, uniform


class Model(NamedTuple):
    kappa: float  # bare angular frequency / H0
    curvature: float  # d in m_e/m_bare = 1 + d*(phi/M_reduced)^2/2
    matter: float
    radiation: float
    electrons: float  # today's electron rest density / critical density


def dust_abundance(initial_field, omega_time):
    t = omega_time
    s = sin(t)
    return 3 * initial_field**2 / 8 * (s * s + (cos(t) - s / t) ** 2)


def dust_abundance_interval(initial_field, omega_time):
    f = 3 * initial_field**2 / 8
    return max(0.0, f * (1 - 1 / omega_time)), f * (
        1 + 1 / omega_time + 1 / omega_time**2
    )


def trajectory(
    model, xi, present_field, norm, *, intervals=1024, phase_step=0.16, record=True
):
    """Finite contacts interleaved with expansion. Units of density are rho_crit,0."""
    k, d, matter, rad, e = model
    cold = matter - present_field - e
    if min(k, norm, phase_step, rad, cold) <= 0 or min(d, e, xi) < 0 or intervals < 2:
        raise ValueError(
            "Use a positive oscillator, physical matter budget and a resolved grid."
        )
    vacuum, bare = 1 - matter - rad, e / norm
    start = log(TCMB / INITIAL_TEMPERATURE)
    grid = [start * (1 - i / intervals) for i in range(intervals + 1)]
    epochs = {-log1p(z): z for z in (ABSORBER_Z, HYDROGEN_Z, 0.0)}
    schedule = sorted(set(grid) | set(epochs))
    positions = set(grid)
    x, p, work = xi, 0.0, 0.0
    initial_v = exp(3 * start)
    k2 = k * k
    initial_energy = bare * d * xi**2 / 2 + initial_v * k2 * xi**2 / 6
    max_error = 0.0
    xs, states, pressure_work, readings = [], [], [], {}

    def density(a, volume, x, p):
        return sqrt(
            (rad / a + cold + bare * (1 + d * x * x / 2)) / volume
            + vacuum
            + (p * p / (volume * volume) + k2 * x * x) / 6
        )

    previous = start
    for stop in schedule:
        width = stop - previous
        volume = exp(3 * previous)
        if width:
            rate = sqrt(k2 + 3 * bare * d / volume) / density(
                exp(previous), volume, x, p
            )
            parts = max(1, ceil(width * rate / phase_step))
            step = width / parts
            half_volume_ratio = exp(1.5 * step)
            for j in range(parts):
                a = exp(previous + (j + 0.5) * step)
                mid = volume * half_volume_ratio
                end = mid * half_volume_ratio
                omega = sqrt(k2 + 3 * bare * d / mid)
                angle = omega * step / density(a, mid, x, p)
                c, s = cos(angle), sin(angle)
                next_x, next_p = (
                    c * x + s * p / (mid * omega),
                    c * p - s * mid * omega * x,
                )
                if record:
                    work += (mid - volume) * (p * p / (mid * volume) - k2 * x * x) / 6
                    work += (
                        (end - mid)
                        * (next_p * next_p / (end * mid) - k2 * next_x * next_x)
                        / 6
                    )
                x, p, volume = next_x, next_p, end
        previous = stop
        if record or stop == grid[-1]:
            a, volume = exp(stop), exp(3 * stop)
            h = density(a, volume, x, p)
            kinetic, potential = p * p / (6 * volume), volume * k2 * x * x / 6
            q = (1 + d * x * x / 2) / norm
            field = kinetic + potential
            if record:
                max_error = max(
                    max_error, abs(bare * d * x * x / 2 + field + work - initial_energy)
                )
                if stop in positions:
                    xs.append(x)
                    pressure_work.append(work)
                    dpressure = -6 * kinetic - (
                        2 * volume * k2 / 3 + bare * d
                    ) * x * p / (volume * h)
                    states.append(
                        (q, e * (q - 1), field, dpressure, kinetic - potential)
                    )
                if stop in epochs:
                    readings[epochs[stop]] = (x, p / volume, field / volume)
    return {
        "x": xs,
        "log_a": grid,
        "table": states,
        "pressure_work": pressure_work,
        "readings": readings,
        "final_x": x,
        "final_field": field,
        "ledger_error": max_error,
    }


def normalized_history(model, xi, *, intervals=1024, phase_step=0.16):
    """Match both the measured mass and the total present matter density."""
    field, norm = 3 * model.matter * xi**2 / 8, 1.0
    for _ in range(24):
        run = trajectory(
            model,
            xi,
            field,
            norm,
            intervals=intervals,
            phase_step=phase_step,
            record=False,
        )
        next_field, next_norm = (
            run["final_field"],
            1 + model.curvature * run["final_x"] ** 2 / 2,
        )
        if abs(next_field - field) < 2e-11 and abs(next_norm - norm) < 2e-12:
            return trajectory(
                model,
                xi,
                next_field,
                next_norm,
                intervals=intervals,
                phase_step=phase_step,
            )
        field, norm = next_field, next_norm
    raise ArithmeticError(
        "Present scalar density and electron mass failed to converge."
    )
