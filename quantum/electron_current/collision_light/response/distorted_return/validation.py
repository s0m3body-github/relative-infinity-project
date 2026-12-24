"""Independent boundary, interior, normalization and quadrature checks on the outgoing field."""

if __name__ == "__main__":
    from simulator.job_budget import enter

    enter(exclusive=True)

from math import sin, sqrt
import numpy as np
from scipy.special import spherical_jn
from ... import generate, radial, scattering
from ..separated_pair import material
from ..spectral_target import reduce
from . import distortion, model, radial_wave


def square_well(mesh):
    grid = radial.mesh(*mesh)
    propagator = distortion.Propagator(grid)
    a, k, q = 2.0, 1.25, 1.8
    v = (k * k - q * q) / 2 * ((grid.r < a).astype(float) + 0.5 * (grid.r == a))
    w, s = propagator.solve(k, 0, v)
    exact = radial_wave.well_s_matrix(k, q, a)
    _, _, hankel, _ = scattering.boundary(0, k * k, grid.r[-1])
    edge = 1 + 2 * w[-1] / (sqrt(grid.w[-1]) * hankel)
    delta = np.angle(exact) / 2
    x = np.array([0.3, 1.1, 1.7])
    actual = x * (
        sqrt(k) * spherical_jn(0, k * x) + distortion.interpolator(grid, x) @ w
    )
    expected = (
        np.exp(1j * delta) * sin(k * a + delta) / sqrt(k) * np.sin(q * x) / sin(q * a)
    )
    high_j = [
        abs(
            radial_wave.outgoing_derivative(j, k, grid.r[-1])
            - scattering.boundary(j, k * k, grid.r[-1])[0]
        )
        for j in (0, 1, 7, 32, 80, 112)
    ]
    return dict(
        mesh=mesh,
        analytic_error=abs(s - exact),
        boundary_vs_volume=abs(edge - s),
        interior_error=float(max(abs(actual - expected))),
        unitarity=abs(abs(s) - 1),
        outgoing_log_derivative=float(max(high_j)),
    )


def shell_checks():
    field = model.FIELDS["channel"]
    cfg, direct, data = reduce.load(34, 40, 54.4, field.source(34, 54.4))
    signature = (generate.TARGET, 54.4, 1, field.orders)
    free = distortion.Kernel(*signature, "free", field.mesh, True)
    original = material.Kernel(*signature)
    channel = distortion.Kernel(*signature, "channel", field.mesh, True)
    errs = dict(free=0.0, unphasing=0.0, hermitian=0.0, negative_eigenvalue=0.0)
    for j in (0, 1, 4, 16, 80, 112):
        labels = [tuple(c[:2]) for c in data["partials"]["54.4"][str(j)]["open"][1:]]
        for x, y in zip(
            free.matrices(j, labels), original.matrices(j, labels), strict=True
        ):
            errs["free"] = max(errs["free"], float(np.max(abs(x - y))))
        phased = channel.matrices(j, labels)
        standing = material.Kernel.matrices(channel, j, labels)
        p = np.array([channel.phases[key] for key in labels])
        for x, y in zip(phased, standing, strict=True):
            errs["unphasing"] = max(
                errs["unphasing"],
                float(np.max(abs(p.conj()[:, None] * x * p[None, :] - y))),
            )
            errs["hermitian"] = max(
                errs["hermitian"], float(np.max(abs(x - x.conj().T)))
            )
            errs["negative_eigenvalue"] = max(
                errs["negative_eigenvalue"], float(-np.linalg.eigvalsh(x)[0])
            )
    r = channel.grid.r
    errs["analytic_ground_field"] = float(
        np.max(abs(channel.potentials[0] + (1 + 1 / r) * np.exp(-2 * r)))
    )
    return dict(errs, **channel.checks)


if __name__ == "__main__":
    checks = dict(
        well=[square_well(m) for m in ((44, 2, 10), (60, 1, 12), (44, 0.5, 12))],
        shell=shell_checks(),
    )
    generate.save_json(model.DATA / "wave-validation.json", checks)
