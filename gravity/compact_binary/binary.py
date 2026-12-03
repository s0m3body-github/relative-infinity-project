"""Compact weak binary, leading secular clock record and split flux, exact arithmetic."""

import argparse
import csv
from fractions import Fraction as F
from math import ceil, comb, factorial
from pathlib import Path

import numpy as np

from gravity.field_equations.hajduch import pi_bounds
from gravity.radiation.hajduch_binary import flux_moment, period_change

HERE = Path(__file__).resolve().parent
# Model fixture in units GM=c=1. One unit GM/c³ is set to one second.
A = F(10000)
ECC = F(3, 5)
MU = F(1, 4)
MASS = F(1, 2)
H = F(80)  # orbital angular momentum per reduced mass
MEAN_MOTION = F(1, 10**6)
E_BIND = -MU / (2 * A)
EYE = np.diag([F(1)] * 3)
# Azimuthally averaged flux times dt/dphi is a quartic in cos(phi).
NODES = [
    (F(-1), F(0)),
    (F(-3, 5), F(4, 5)),
    (F(0), F(1)),
    (F(3, 5), F(4, 5)),
    (F(1), F(0)),
]
WEIGHTS = list(map(F, ("39/256", "625/2304", "11/72", "625/2304", "39/256")))


def quadrupole(m):
    return m - EYE * (np.trace(m) / 3)


def hemisphere(third):
    """Azimuthal TT norm at w²=0,1/2,1 fixes an even quartic in polar cosine w."""
    a, d, s = third.diagonal()
    b = third[0, 1]
    assert third[0, 2] == third[1, 2] == 0
    norm = (third * third).sum()

    def azimuth(w2):
        transverse = 1 - w2
        squared = transverse * (a * a + d * d + 2 * b * b) / 2 + w2 * s * s
        projected = (
            transverse**2 * (3 * (a * a + d * d) / 8 + a * d / 4 + b * b / 2)
            + transverse * w2 * s * (a + d)
            + w2 * w2 * s * s
        )
        return norm - 2 * squared + projected / 2

    c0 = azimuth(F(0))
    c4 = 2 * (azimuth(F(1)) + c0 - 2 * azimuth(F(1, 2)))
    c2 = azimuth(F(1)) - c0 - c4
    return [c0, c2, c4]


def higher_moments(pos, vel, r):
    """Differentiate the Newtonian relative equation through fifth order at one event."""
    position = [pos, vel]
    radius2 = [r * r]
    inverse_cube = [1 / r**3]
    for n in range(4):
        if n:
            radius2.append(sum(position[j] @ position[n - j] for j in range(n + 1)))
            # s f' = -(3/2) f s', with s=r² and f=s^(-3/2).
            fn = sum(
                (F(-3, 2) * j - (n - j)) * radius2[j] * inverse_cube[n - j]
                for j in range(1, n + 1)
            ) / (n * radius2[0])
            inverse_cube.append(fn)
        rhs = sum(
            (position[j] * inverse_cube[n - j] for j in range(n + 1)),
            np.zeros(3, dtype=object),
        )
        position.append(-rhs / ((n + 1) * (n + 2)))
    return [
        MU
        * factorial(n)
        * quadrupole(
            sum(
                (np.outer(position[j], position[n - j]) for j in range(n + 1)),
                np.zeros((3, 3), dtype=object),
            )
        )
        for n in range(6)
    ]


def interface_current(radial, r, vel):
    """Cross-field energy and flux at a moving internal face, in units with 4πG factored out."""
    # The face crosses +r/4 from the mass center, between the bodies at ±r/2.
    # Its instantaneous normal is radial. Hold the spatial test point fixed for partial_t.
    gradients = []
    hessians = []
    adot = []
    grad_adot = []
    for sign in (1, -1):
        displ = (F(1, 4) - F(sign, 2)) * r
        distance = abs(displ)
        gradient = -MASS * displ * radial / distance**3
        hessian = MASS * (3 * np.outer(radial, radial) - EYE) / distance**3
        body_velocity = sign * vel / 2
        gradients.append(gradient)
        hessians.append(hessian)
        adot.append(-(gradient @ body_velocity))
        grad_adot.append(-(hessian @ body_velocity))
    density = gradients[0] @ gradients[1]
    d_density = grad_adot[0] @ gradients[1] + grad_adot[1] @ gradients[0]
    flux = -adot[0] * gradients[1] - adot[1] * gradients[0]
    flux_jacobian = -sum(
        (
            np.outer(gradients[1 - i], grad_adot[i]) + adot[i] * hessians[1 - i]
            for i in range(2)
        ),
        np.zeros((3, 3), dtype=object),
    )
    assert d_density + np.trace(flux_jacobian) == 0
    velocity = vel / 4
    outward = (flux - density * velocity) @ radial
    assert outward == -(flux - density * velocity) @ (-radial)
    return outward


def orbit(c, s):
    assert c * c + s * s == 1 and H**2 == A * (1 - ECC**2)
    radial = np.array([c, s, F(0)], dtype=object)
    r = H * H / (1 + ECC * c)
    pos = r * radial
    vel = np.array([-s, ECC + c, F(0)], dtype=object) / H
    acc = -radial / r**2
    jerk = -(vel - 3 * radial * (radial @ vel)) / r**3
    outer = np.outer
    second = MU * quadrupole(outer(pos, acc) + outer(acc, pos) + 2 * outer(vel, vel))
    third = MU * quadrupole(
        outer(pos, jerk) + outer(jerk, pos) + 3 * (outer(vel, acc) + outer(acc, vel))
    )
    moments = higher_moments(pos, vel, r)
    assert np.array_equal(second, moments[2]) and np.array_equal(third, moments[3])
    reaction = -F(2, 5) * (moments[5] @ pos)
    mechanical = MU * (vel @ reaction)
    near_derivative = ((moments[1] * moments[5]).sum() - (third * third).sum()) / 5
    # Integrated cross field stress is -(m1 m2/r) n_i n_j.
    # Omitting it violates the second moment of local momentum conservation.
    integrated = MU * outer(vel, vel) - MASS**2 / r * outer(radial, radial)
    assert np.array_equal(2 * quadrupole(integrated), second)
    assert not np.array_equal(2 * quadrupole(MU * outer(vel, vel)), second)
    coeff = hemisphere(third)
    north = sum(a / F(2 * j + 1) for j, a in enumerate(coeff)) / 4
    north_z = sum(a / F(2 * j + 2) for j, a in enumerate(coeff)) / 4
    power = 2 * north
    assert (
        power == (third * third).sum() / 5 and mechanical + power + near_derivative == 0
    )
    # Inversion-related half sources contribute coherently in the leading quadrupole.
    half_integrated = MASS * outer(vel / 2, vel / 2) - MASS**2 / (2 * r) * outer(
        radial, radial
    )
    assert np.array_equal(4 * quadrupole(half_integrated), second)
    half_wave = third / 2
    joined_power = ((half_wave + half_wave) ** 2).sum() / 5
    separate_power = 2 * (half_wave**2).sum() / 5
    assert joined_power == power == 2 * separate_power
    assert power == F(8, 15) * MU**2 / r**4 * (
        12 * (vel @ vel) - 11 * (radial @ vel) ** 2
    )
    angular = F(2, 5) * (second[0] @ third[1] - second[1] @ third[0])
    # Boundary flux on an entire perpendicular bisector. Finite disk + analytic tail.
    plane = r / 2
    disk = r * 3
    inward_cross = MASS**2 / 4 * (1 / plane**2 - 1 / (plane**2 + disk**2))
    self_out = 2 * MASS**2 * disk**2 / (8 * (plane**2 + disk**2) ** 2)
    measured_disk = inward_cross - self_out
    outside = MASS**2 / (4 * (plane**2 + disk**2)) + self_out
    assert measured_disk + outside == MASS**2 / r**2
    assert np.array_equal(MASS * acc / 2, -(measured_disk + outside) * radial)
    # Same wave packets, same transported cuts: integrate each aberrated ring.
    gamma, beta = F(5, 4), F(3, 5)
    for side in (-1, 1):
        moments = [
            sum(a / F(2 * j + k + 1) for j, a in enumerate(coeff)) * side**k / 4
            for k in (0, 1)
        ]
        energy = (
            gamma
            * sum(
                a * (F(1, 2 * j + 1) + beta * side / F(2 * j + 2))
                for j, a in enumerate(coeff)
            )
            / 4
        )
        momentum = (
            gamma
            * sum(
                a * (beta / F(2 * j + 1) + side / F(2 * j + 2))
                for j, a in enumerate(coeff)
            )
            / 4
        )
        assert (energy, momentum) == (
            gamma * (north + beta * side * north_z),
            gamma * (side * north_z + beta * north),
        )
        assert moments == [north, side * north_z]
    # Local metric and matter tangent transformed together (x0=ct).
    u = MASS / r
    metric = np.diag([-(1 - 2 * u), 1 + 2 * u, 1 + 2 * u, 1 + 2 * u])
    dx = np.array([F(1), *(vel / 2)], dtype=object)
    boost = np.array(
        [
            [gamma, 0, 0, gamma * beta],
            [0, 1, 0, 0],
            [0, 0, 1, 0],
            [gamma * beta, 0, 0, gamma],
        ],
        dtype=object,
    )
    inverse = boost.copy()
    inverse[0, 3] = inverse[3, 0] = -gamma * beta
    transformed = boost @ dx
    assert (
        dx @ metric @ dx == transformed @ (inverse.T @ metric @ inverse) @ transformed
    )
    # Re-label the very same two simultaneous-in-CM endpoints with an in-plane boost.
    longitudinal = boost[[0, 3, 2, 1]][:, [0, 3, 2, 1]]
    flat = np.diag([-1, 1, 1, 1])
    separation = np.array([0, *pos], dtype=object)
    rest = np.array([1, 0, 0, 0], dtype=object)
    transformed_separation = longitudinal @ separation
    assert (longitudinal @ rest) @ flat @ transformed_separation == 0
    assert transformed_separation @ flat @ transformed_separation == r * r
    assert transformed_separation[0] == gamma * beta * pos[0]
    inverse_x = inverse[[0, 3, 2, 1]][:, [0, 3, 2, 1]]
    dtangent = longitudinal @ dx
    assert dtangent @ (inverse_x.T @ metric @ inverse_x) @ dtangent == dx @ metric @ dx
    return {
        "interface_energy_flux_times_4piG": interface_current(radial, r, vel),
        "tidal_norm2": 6 * MASS**2 / r**6,
        "cos_phi": c,
        "sin_phi": s,
        "r": r,
        "relative_speed2": vel @ vel,
        "force_on_each": MASS**2 / r**2,
        "flux_disk": measured_disk,
        "flux_tail": outside,
        "clock_factor_weak": 1 - u - (vel @ vel) / 8,
        "rr_accel_A_x": reaction[0] / 2,
        "rr_accel_A_y": reaction[1] / 2,
        "mechanical_rr_power": mechanical,
        "near_energy_derivative": near_derivative,
        "mechanical_rr_torque": MU * (pos[0] * reaction[1] - pos[1] * reaction[0]),
        "power": power,
        "power_if_interference_omitted": separate_power,
        "north_power": north,
        "north_cpz": north_z,
        "angular_flux": angular,
        "dt_dphi": r * r / H,
    }


def integrate(rows, key):
    return sum(
        w * row[key] * row["dt_dphi"] for row, w in zip(rows, WEIGHTS, strict=True)
    )


def save(path, rows):
    with path.open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=rows[0])
        w.writeheader()
        w.writerows(rows)


def run(out, tol):
    if tol <= 0:
        raise ValueError("Choose a positive absolute tolerance.")
    out.mkdir(parents=True, exist_ok=True)
    for k, moment in enumerate([F(1), F(0), F(1, 2), F(0), F(3, 8)]):
        assert sum(w * c**k for w, (c, s) in zip(WEIGHTS, NODES, strict=True)) == moment
    rows = [orbit(c, s) for c, s in NODES]
    assert any(row["interface_energy_flux_times_4piG"] != 0 for row in rows)
    for c, s in NODES:
        assert orbit(c, s)["power"] == orbit(c, -s)["power"]
    avg = MEAN_MOTION * integrate(rows, "power")
    assert H**2 == A * (1 - ECC**2)
    # The square root of 1-e² in this fixture is exactly 4/5.
    assert avg == F(32, 5) * MU**2 / A**5 * flux_moment(ECC) / (F(4, 5) ** 7)
    loss_J = MEAN_MOTION * integrate(rows, "angular_flux")
    assert (
        loss_J
        == F(32, 5) * MU**2 / (A**3 * 100) * (1 + F(7, 8) * ECC**2) / (1 - ECC**2) ** 2
    )
    # Mechanical radiation-reaction power times dt/dphi can have higher harmonics.
    # Integrate a degree <= 10 polynomial using eleven distinct rational cosines.
    # r-derivatives through order five give at most this degree after dwell weighting.
    times = [F(j, 5) for j in range(10)] + [None]
    more = []
    for t in times:
        c, s = (
            (-1, 0) if t is None else ((1 - t * t) / (1 + t * t), 2 * t / (1 + t * t))
        )
        more.append(orbit(F(c), F(s)))

    def exact_mean(key):
        nodes = [entry["cos_phi"] for entry in more]
        result = F(0)
        for j, xj in enumerate(nodes):
            coeffs = [F(1)]
            for i, xi in enumerate(nodes):
                if i == j:
                    continue
                poly = [F(0)] * (len(coeffs) + 1)
                for k, v in enumerate(coeffs):
                    poly[k] -= xi * v / (xj - xi)
                    poly[k + 1] += v / (xj - xi)
                coeffs = poly
            weight = sum(
                v * F(comb(k, k // 2), 2**k) for k, v in enumerate(coeffs) if k % 2 == 0
            )
            result += weight * more[j][key] * more[j]["dt_dphi"]
        return result

    assert exact_mean("mechanical_rr_power") == -integrate(rows, "power")
    assert exact_mean("near_energy_derivative") == 0
    assert exact_mean("mechanical_rr_torque") == -integrate(rows, "angular_flux")
    half_z = integrate(rows, "north_cpz") / integrate(rows, "power")
    assert 0 < half_z < F(1, 2)
    # Secular local count change equals Pdot at the first dissipative order.
    coeff = 3 * integrate(rows, "power") / (-E_BIND)
    scale = max(10, ceil(coeff / tol))
    while True:
        low, high = pi_bounds(scale)
        lo, hi = -coeff * high, -coeff * low
        if hi - lo <= tol:
            break
        scale *= 2
    save(out / "orbit.csv", rows)
    save(
        out / "secular.csv",
        [
            {
                "mean_power": avg,
                "mean_angular_flux": loss_J,
                "clock_hz": 1,
                "newtonian_period_s_per_pi": 2 / MEAN_MOTION,
                "leading_count_loss_low": -2 * coeff * high**2 / MEAN_MOTION,
                "leading_count_loss_high": -2 * coeff * low**2 / MEAN_MOTION,
                "delta_count_over_count_per_pi": -coeff,
                "chirp_low": lo,
                "chirp_high": hi,
                "north_energy_fraction": F(1, 2),
                "north_cpz_over_total_energy": half_z,
                "boosted_total_E_over_cm": F(5, 4),
                "boosted_total_cpz_over_cm": F(3, 4),
            }
        ],
    )
    with (HERE / "measurements.csv").open() as f:
        inputs = {r["quantity"]: F(r["value"]) for r in csv.DictReader(f)}
    pred = period_change(
        inputs["period_days"],
        inputs["eccentricity"],
        inputs["pulsar_mass_solar"],
        inputs["companion_mass_solar"],
        F("1e-19"),
    )
    estimate = inputs["observed_Pdot"] - inputs["galactic_Pdot"]
    assert estimate == inputs["intrinsic_Pdot"]
    zlo, zhi = [(estimate - p) / inputs["intrinsic_error"] for p in reversed(pred)]
    save(
        out / "comparisons.csv",
        [
            {
                "record": "B1913+16 intrinsic period derivative",
                "prediction_low": pred[0],
                "prediction_high": pred[1],
                "measured": estimate,
                "quoted_error": inputs["intrinsic_error"],
                "residual_low": zlo,
                "residual_high": zhi,
            },
            {
                "record": "Rb/Cs annual fractional semiamplitude",
                "prediction_low": 0,
                "prediction_high": 0,
                "measured": inputs["RbCs_amplitude"],
                "quoted_error": inputs["RbCs_error"],
                "residual_low": inputs["RbCs_amplitude"] / inputs["RbCs_error"],
                "residual_high": inputs["RbCs_amplitude"] / inputs["RbCs_error"],
            },
        ],
    )
    print(
        "Fractional cycle-count change",
        float(lo),
        float(hi),
        "north cp_z/E",
        float(half_z),
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, default=HERE / "results")
    p.add_argument("--tolerance", type=F, default=F("1e-18"))
    a = p.parse_args()
    run(a.out, a.tolerance)
