"""Leading finite-cloud moments of the two-cloud tungsten phase in radians."""

from itertools import product
from math import fsum, hypot, pi, sqrt
from . import apparatus as app
from . import newtonian
from .action import disk_strips, phase
from .analyse import MEASURED, STAT_ERROR, published_transfer


def broadening(vertical, horizontal, curvature):
    return (vertical**2 - horizontal**2) * curvature / 2


def axial_derivatives(z, panels):
    """Second and fourth z derivatives of U/G, including both annular faces."""
    top, bottom = z + app.HEIGHT / 2, z - app.HEIGHT / 2
    pieces2, pieces4 = [], []
    for centre in (2 * app.RADIUS, 2 * sqrt(3) * app.RADIUS):
        for r, w in disk_strips(centre, panels):
            for t, sign in ((top, 1), (bottom, -1)):
                d = hypot(r, t)
                wt = 6 * app.TUNGSTEN_DENSITY * w * sign
                pieces2.append(-wt * t / d**3)
                pieces4.append(wt * 3 * t * (3 * r * r - 2 * t * t) / d**7)
    for ri, ro, h, offset, rho in app.rings():
        for r, radial in ((ri, -1), (ro, 1)):
            for t, face in ((top - offset + h / 2, 1), (top - offset - h / 2, -1)):
                d = hypot(r, t)
                wt = 2 * pi * rho * radial * face
                pieces2.append(wt * t / d)
                pieces4.append(-wt * 3 * r * r * t / d**5)
    r = app.NOMINAL.hardware_radius
    t = top - app.NOMINAL.hardware_above_platform
    d = hypot(r, t)
    pieces2.append(app.HARDWARE_KG / 2 * (2 * t * t - r * r) / d**5)
    pieces4.append(
        app.HARDWARE_KG / 2 * (24 * t**4 - 72 * r * r * t * t + 9 * r**4) / d**9
    )
    return fsum(pieces2), fsum(pieces4)


def moments(panels=6):
    setup = app.NOMINAL
    T = setup.pulse_spacing
    recoil = app.HBAR * app.K / app.RECOIL_MASS
    factor = app.G * app.RECOIL_MASS / app.HBAR
    rows = []
    for upper, direction in product((False, True), (-1, 1)):
        apex = setup.cloud_separation * upper
        # The lower launch-to-apex distance is rounded to 0.60 m. Preserve the
        # better known apex separation for the second time of flight.
        flight = sqrt(2 * (0.60 + apex) / setup.earth_g)
        sums = [[] for _ in range(5)]
        for t, wt in app.times(setup, panels):
            tau = flight + t - T - setup.apex_delay
            z = apex - setup.earth_g * (t - T - setup.apex_delay) ** 2 / 2
            for cfg, sign in ((setup.close, 1), (setup.far, -1)):
                weight = factor * wt * direction * sign * (-1 if upper else 1) / 2
                for centre in cfg:
                    u, v = [
                        axial_derivatives(z + direction * recoil * b - centre, panels)
                        for b in (min(t, T), max(0, t - T))
                    ]
                    difference = [weight * (a - b) for a, b in zip(u, v)]
                    for col, value in zip(
                        sums,
                        (
                            difference[0],
                            difference[0] * tau**2,
                            difference[1],
                            difference[1] * tau**2,
                            difference[1] * tau**4,
                        ),
                    ):
                        col.append(value)
        rows.append(tuple(map(fsum, sums)))
    return rows


def corrections(rows, sz, sr=0.003, vz=0.00284, vr=0.006):
    second = fourth = 0.0
    velocity = vz**2 - vr**2
    for (a, b, c, d, e), vertical in zip(rows, sz, strict=True):
        offset = vertical**2 - sr**2
        second += broadening(vertical, sr, a) + b * velocity / 2
        fourth += (c * offset**2 + 2 * d * offset * velocity + e * velocity**2) / 8
    return second, fourth


def force_control(panels=4, step=0.0008):
    """Independent polar-column acceleration and finite differences across the cloud."""
    setup = app.NOMINAL
    T = setup.pulse_spacing
    recoil = app.HBAR * app.K / app.RECOIL_MASS
    columns = newtonian.cylinder_columns(1.0, panels)
    counts = []
    for upper, direction in product((False, True), (-1, 1)):
        apex = setup.cloud_separation * upper
        flight = sqrt(2 * (0.60 + apex) / setup.earth_g)
        for t, wt in app.times(setup, panels * 2):
            dt = flight + t - T - setup.apex_delay
            variance = 0.00275**2 - 0.003**2 + dt**2 * (0.00284**2 - 0.006**2)
            width = min(t, 2 * T - t)
            factor = app.G * app.K * wt * width * (-1 if upper else 1) / 2
            z = apex - setup.earth_g * (t - T - setup.apex_delay) ** 2 / 2
            for u, wu in app.gauss4(-0.5, 0.5, 1):
                arm = z + direction * recoil * (t / 2 + u * width)
                vals = [
                    fsum(
                        sign
                        * newtonian.acceleration(
                            arm + j * step - centre, setup, columns
                        )
                        for cfg, sign in ((setup.close, 1), (setup.far, -1))
                        for centre in cfg
                    )
                    for j in (-2, -1, 0, 1, 2)
                ]
                a, b, c, d, e = vals
                derivative = (-a + 16 * b - 30 * c + 16 * d - e) / (12 * step**2)
                fourth = (a - 4 * b + 6 * c - 4 * d + e) / step**4
                counts.append(
                    factor
                    * wu
                    * (c + variance * derivative / 2 + variance**2 * fourth / 8)
                )
    return fsum(counts)


def report(panels=8):
    nominal = phase(panels=panels)
    rows = moments(panels)
    two, four = corrections(rows, [0.00275] * 4)
    quad = [
        corrections(rows, sz, sr, vz)[0]
        for sz in product((0.0023, 0.0032), repeat=4)
        for sr, vz in product((0.0028, 0.0032), (0.00274, 0.00294))
    ]
    pub, combined = published_transfer()
    reference = force_control()
    return dict(
        panels=panels,
        measured=MEASURED,
        stat_sigma=STAT_ERROR,
        nominal=nominal,
        nominal_residual=nominal - MEASURED,
        nominal_g_sigma=nominal * app.G_SIGMA / app.G,
        quadratic_rad=two,
        quartic_rad=four,
        cloud_phase=nominal + two + four,
        cloud_residual=nominal + two + four - MEASURED,
        reference_cloud_phase=reference,
        reference_residual=reference - MEASURED,
        cloud_minus_reference=nominal + two + four - reference,
        quadratic_sensitivity=[min(quad), max(quad)],
        selected_horizontal_speed_sensitivity={
            str(v): sum(corrections(rows, [0.00275] * 4, vr=v))
            for v in (0.004, 0.006, 0.008)
        },
        apparatus_transfer=pub,
        apparatus_sigma=0.000051,
        combined_sigma=combined,
        transfer_residual=pub - MEASURED,
        transfer_z=(pub - MEASURED) / combined,
    )


if __name__ == "__main__":
    import json

    print(json.dumps(report(), indent=2))
