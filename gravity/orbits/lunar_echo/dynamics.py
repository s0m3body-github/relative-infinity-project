"""Integrate the relative Earth–Moon state under external gravity in barycentric TDB."""

import erfa
import numpy as np
from scipy.integrate import solve_ivp
from scipy.interpolate import CubicHermiteSpline, CubicSpline, make_interp_spline
from scipy.spatial.transform import Rotation

from gravity.orbits.mercury.ranges import DAY, epv, header_constants
from gravity.orbits.mercury.tracking import point_mass

from .light_time import MU
from .normal_points import split_relative

EXTERNAL = (10, 1, 2, 4, 5, 6, 7, 8, 9)
TOTAL = MU[399] + MU[301]
IDENTITY = np.eye(3)


def figure_tensor(pole, j2):
    return 0.5 * j2 * (IDENTITY - 3 * np.outer(pole, pole))


def figure_force(direction, tensor):
    """Gradient of (n·T·n)/r³, apart from the common 1/r⁴."""
    t = tensor @ direction
    return 2 * t - 5 * (direction @ t) * direction


def harmonics(degree, n, cosine, sine):
    """Unnormalized zonal and tesseral potential and its Cartesian gradient at unit radius."""
    x, y, z = n
    if degree == 3:
        derivatives = ((5 * z**3 - 3 * z) / 2, (15 * z * z - 3) / 2, 15 * z, 15.0, 0.0, 0.0)
    elif degree == 4:
        derivatives = (
            (35 * z**4 - 30 * z * z + 3) / 8,
            (35 * z**3 - 15 * z) / 2,
            (105 * z * z - 15) / 2,
            105 * z,
            105.0,
            0.0,
        )
    else:
        raise ValueError("This expansion implements degrees 3 and 4")
    w, power, previous = complex(x, y), 1 + 0j, 0j
    value = dx = dy = dz = 0.0
    if len(cosine) != len(sine):
        raise ValueError("Both harmonic coefficient arrays must have the same length")
    for m in range(len(cosine)):
        c, s = cosine[m], sine[m]
        term = c * power.real + s * power.imag
        value += derivatives[m] * term
        dz += derivatives[m + 1] * term
        dx += m * derivatives[m] * (c * previous.real + s * previous.imag)
        dy += m * derivatives[m] * (-c * previous.imag + s * previous.real)
        previous, power = power, w * power
    grad = np.array([dx, dy, dz])
    return value, grad - ((degree + 1) * value + n @ grad) * n


class Forcing:
    def __init__(self, ep, pck, start, end, spacing=0.5, higher_shapes="none"):
        h = header_constants("de421")
        self.radii = h["RE"], h["AM"]
        self.love = h["K2E2"], h["K2M"]
        self.mu = np.array([MU[i] for i in (*EXTERNAL, 399, 301)])
        days = np.arange(start - 2, end + 3, spacing)
        states = np.array([epv(ep, b, 2451545.0, days, True) for b in (*EXTERNAL, 3)])
        pos, vel = states.transpose(1, 3, 0, 2)
        self.external = CubicHermiteSpline(
            days, pos[:, :-1] - pos[:, -1:], vel[:, :-1] - vel[:, -1:]
        )
        self.bary_velocity = CubicSpline(days, vel[:, -1] / DAY)
        earth_poles = erfa.c2i06a(2451545.0, days)[:, 2, :]
        earth_tensor = np.array([figure_tensor(p, h["J2E"]) for p in earth_poles])
        moon_frame = Rotation.from_euler(
            "ZXZ", pck.segments[0].compute(2451545.0, days, False).T
        ).as_matrix()
        principal = np.diag(
            [h["J2M"] / 2 + 3 * h["C22M"], h["J2M"] / 2 - 3 * h["C22M"], -h["J2M"]]
        )
        moon_tensor = moon_frame @ principal @ moon_frame.transpose(0, 2, 1)
        self.tensors = CubicSpline(days, np.stack((earth_tensor, moon_tensor), axis=1))
        self.higher_shapes = higher_shapes
        if higher_shapes != "none":
            self.moon_frame = CubicSpline(days, moon_frame)
            self.earth_pole = CubicSpline(days, earth_poles)
            self.lunar_coefficients = {}
            self.earth_zonal = {}
            for ell in (3, 4):
                c = [-h[f"J{ell}M"]] + [h[f"C{ell}{m}M"] for m in range(1, ell + 1)]
                s = [0] + [h[f"S{ell}{m}M"] for m in range(1, ell + 1)]
                self.lunar_coefficients[ell] = c, s
                self.earth_zonal[ell] = -h[f"J{ell}E"]
        # The only translational lunar kernel state used by this equation is the seed at the first epoch.
        self.seed = np.subtract(
            ep[3, 301].compute_and_differentiate(2451545.0, start),
            ep[3, 399].compute_and_differentiate(2451545.0, start),
        ).ravel()
        self.start, self.end = start, end
        self.reference = None
        self.fixed_reference_steps = False

    def rhs(self, t, state, beta, torque):
        r, vday = state[:3], state[3:6]
        radius = np.linalg.norm(r)
        n = r / radius
        xe, xm = split_relative(0, r, MU[399], MU[301])
        ve, vm = split_relative(self.bary_velocity(t), vday / DAY, MU[399], MU[301])
        x = np.vstack((self.external(t), xe, xm))
        v = np.vstack((self.external(t, 1) / DAY + self.bary_velocity(t), ve, vm))
        diff = x[None, :, :] - x[:, None, :]
        distance = np.linalg.norm(diff, axis=2)
        np.fill_diagonal(distance, np.inf)
        potentials = (1 / distance) @ self.mu
        acc = np.einsum("ij,ijk,j->ik", 1 / distance**3, diff, self.mu)
        # Reuse the same barycentric 1PN point-mass law as the dated Mercury study.
        both = []
        for i in (-2, -1):
            keep = np.arange(len(x)) != len(x) + i
            a, _ = point_mass(
                x[i],
                v[i],
                x[keep],
                v[keep],
                acc[keep],
                potentials[keep],
                self.mu[keep],
                beta,
            )
            both.append(a)
        a = both[1] - both[0]
        tensors = self.tensors(t)
        for j, (host, companion, center) in enumerate(((399, 301, xe), (301, 399, xm))):
            R = self.radii[j]
            # Equilibrium degree-two deformation from the companion and the Sun.
            for towards, mu in (
                (r if j == 0 else -r, MU[companion]),
                (x[0] - center, MU[10]),
            ):
                d = np.linalg.norm(towards)
                s = towards / d
                tensors[j] += (
                    0.5
                    * self.love[j]
                    * (mu / MU[host])
                    * (R / d) ** 3
                    * (3 * np.outer(s, s) - IDENTITY)
                )
            a += TOTAL * R**2 / radius**4 * figure_force(n, tensors[j])
        if self.higher_shapes != "none":
            rotation, pole = self.moon_frame(t), self.earth_pole(t)
            moon_to_earth = rotation.T @ -n
            z = n @ pole
            angular = ((5 * z**3 - 3 * z) / 2, (35 * z**4 - 30 * z * z + 3) / 8)
            derivative = ((15 * z * z - 3) / 2, (35 * z**3 - 15 * z) / 2)
            for ell in (3, 4):
                earth_gradient = (
                    derivative[ell - 3] * (pole - z * n)
                    - (ell + 1) * angular[ell - 3] * n
                )
                if self.higher_shapes in ("earth", "both"):
                    a += (
                        TOTAL
                        / radius**2
                        * (self.radii[0] / radius) ** ell
                        * self.earth_zonal[ell]
                        * earth_gradient
                    )
                if self.higher_shapes in ("moon", "both"):
                    _, lunar_gradient = harmonics(
                        ell, moon_to_earth, *self.lunar_coefficients[ell]
                    )
                    a -= (
                        TOTAL
                        / radius**2
                        * (self.radii[1] / radius) ** ell
                        * (rotation @ lunar_gradient)
                    )
        if torque:
            # Leading circular equivalent of DE421's independently published lunar recession.
            tangent = vday - (n @ vday) * n
            recession = 0.03814 / (1000 * 365.25 * DAY)  # km/s
            a += (
                0.5
                * np.sqrt(TOTAL / 384400.0**3)
                * recession
                * tangent
                / np.linalg.norm(tangent)
            )
        out = np.empty_like(state)
        out[:3], out[3:6] = vday, a * DAY**2
        if len(state) > 6:
            # Newtonian tangent used only to choose corrections. Reintegrate the full nonlinear force.
            h = TOTAL / radius**3 * (3 * np.outer(n, n) - IDENTITY)
            for i, weight in ((-1, MU[399] / TOTAL), (-2, MU[301] / TOTAL)):
                dx = x[i] - x[:-2]
                d = distance[i, :-2]
                w = self.mu[:-2] / d**3
                h += weight * (
                    3 * dx.T @ ((w / d**2)[:, None] * dx) - sum(w) * IDENTITY
                )
            tangent = state[6:].reshape(6, 6)
            out[6:24] = tangent[3:].ravel()
            out[24:] = (DAY**2 * h @ tangent[:3]).ravel()
        return out

    def prepare_reference(self, beta, torque, fixed=True):
        """Condition the numerical integration using a coarse orbit from these same forces and seed."""
        paths = self.integrate(self.seed, beta, 1.0, torque)
        dates = np.arange(self.start, self.end + 1)
        self.reference = make_interp_spline(dates, paths(dates)[:3].T, k=7)
        self.fixed_reference_steps = fixed

    def integrate(self, initial, beta, step, torque, variation=False):
        y = np.r_[initial, np.eye(6).ravel()] if variation else initial.copy()
        ref = self.reference

        def rhs(t, state):
            if ref is None:
                return self.rhs(t, state, beta, torque)
            physical = state.copy()
            physical[:3] += ref(t)
            physical[3:6] += ref(t, 1)
            change = self.rhs(t, physical, beta, torque)
            change[:3] = state[3:6]
            change[3:6] -= ref(t, 2)
            return change

        if ref is not None:
            y[:3] -= ref(self.start)
            y[3:6] -= ref(self.start, 1)
        # Identical grids during small state corrections avoid fitting integration-step jitter.
        # The fixed-grid computation is checked by explicit halving of both step and forcing grid.
        fixed = ref is not None and self.fixed_reference_steps
        sol = solve_ivp(
            rhs,
            (self.start, self.end),
            y,
            method="DOP853",
            max_step=step,
            first_step=step if fixed else None,
            rtol=1e-6 if fixed else 3e-13,
            atol=1e-6 if fixed else 2e-11,
            dense_output=True,
        )
        if not sol.success:
            raise ArithmeticError(sol.message)
        if fixed and not np.allclose(np.diff(sol.t)[:-1], step, rtol=0, atol=1e-10):
            raise ArithmeticError(
                "The fixed-step convergence run subdivided an interior step"
            )
        if ref is None:
            return sol.sol

        def restored(t):
            physical = sol.sol(t)
            physical[:3] += ref(t).T
            physical[3:6] += ref(t, 1).T
            return physical

        return restored
