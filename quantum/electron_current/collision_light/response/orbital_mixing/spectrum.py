"""Small spectral representation of one common-strength contact and its finite angular detector."""

from math import cos, pi, radians, sqrt
import numpy as np
from ... import readout
from ..material_channels import measurements, model
from .contact import dipoles


def resolve(count, energy, J, kind):
    data = model.material(count)
    e, key = str(float(energy)), str(J)
    row = data["partials"][e][key]
    b, h = model.split(data, row)
    v = np.array([[complex(*c[s]) for s in (2, 3)] for c in b])
    local = dipoles(count)[e][key]
    d = local["dipole"]
    D = np.zeros((len(b), len(b)))
    D[0, 1:] = D[1:, 0] = d
    if kind in ("mixed", "elastic-mixed"):
        C = np.array(row["coupling"])
        u = np.array([[complex(*c[s]) for s in (2, 3)] for c in h])
        if kind == "elastic-mixed":
            C = np.column_stack((local["ground"], C))
            u = np.vstack((np.array([complex(*row["open"][0][s]) for s in (2, 3)]), u))
        # Only the row space of C can return from hidden channels.
        _, _, vt = np.linalg.svd(C, full_matrices=False)
        active = C @ vt.T
        V = np.block([[D, active], [active.T, np.zeros((len(vt), len(vt)))]])
        incoming = np.vstack((v, vt @ u))
    elif kind == "sequential-dipole":
        waves, _ = model.update(
            data, row, "coulomb", measurements.calibration(count, "coulomb")
        )
        incoming = np.array([waves[c[0], c[1]] for c in b])
        V = D
    else:
        raise ValueError(f"Unknown spectral contact {kind}")
    values, axes = np.linalg.eigh(V)
    return b, values, axes[: len(b)], axes.T @ incoming


class AngularResponse:
    def __init__(self, count, energy, angles, kind):
        baseline = (
            model.wave_model(count, "raw", 0.0)
            if kind != "sequential-dipole"
            else model.wave_model(
                count, "coulomb", measurements.calibration(count, "coulomb")
            )
        )
        data = model.material(count)
        full = [readout.amplitudes(baseline, energy, a)[1:] for a in angles]
        self.baseline = np.array([[z for _, z in group] for group in full])
        self.weights = np.array(
            [
                [
                    [k * (2 if i == 2 else 1) * w for w in readout.SPIN_WEIGHTS]
                    for i, (k, _) in enumerate(group)
                ]
                for group in full
            ]
        )
        ki = sqrt(2 * energy / readout.HARTREE_EV)
        values = []
        terms = []
        for J in range(baseline["settings"]["lmax"] + 1):
            b, v, axes, components = resolve(count, energy, J, kind)
            angular = np.zeros((len(angles), 3, len(b)), complex)
            for i, (a, j, *_) in enumerate(b):
                label = data["visible"].index(a)
                l = data["orbitals"][a][0]
                k = sqrt(ki**2 + 2 * (data["orbitals"][0][2] - data["orbitals"][a][2]))
                for m in range(l + 1):
                    pref = (
                        sqrt(pi * (2 * J + 1))
                        / (1j * sqrt(ki * k))
                        * 1j ** (J - j)
                        * readout.cg(l, m, j, -m, J)
                    )
                    angular[:, label - 1 + m, i] = [
                        pref * readout.harmonic(j, -m, cos(radians(x))) for x in angles
                    ]
            proj = angular @ axes
            for i, lam in enumerate(v):
                terms.append(proj[:, :, i, None] * components[i])
                values.append(lam)
        self.values = np.array(values)
        self.terms = np.array(terms).reshape(len(values), -1)
        slopes = (abs(self.values) @ abs(self.terms)).reshape(self.baseline.shape)
        bounds = np.sum(self.weights * slopes**2, axis=2)
        self.norm_bounds = np.sqrt(
            np.stack(
                (bounds[:, 0], bounds[:, 1] + bounds[:, 2], bounds.sum(axis=1)), axis=1
            )
        )

    def amplitudes(self, g):
        t = 1j * self.values * g
        return self.baseline + ((t / (1 - t / 2)) @ self.terms).reshape(
            self.baseline.shape
        )

    def intensities(self, g):
        components = np.sum(self.weights * abs(self.amplitudes(g)) ** 2, axis=2)
        return np.stack(
            (
                components[:, 0],
                components[:, 1] + components[:, 2],
                components.sum(axis=1),
            ),
            axis=1,
        )

    def total_derivative(self, g):
        t = 1j * self.values * g
        slope = ((1j * self.values / (1 - t / 2) ** 2) @ self.terms).reshape(
            self.baseline.shape
        )
        return np.sum(
            2 * self.weights * (np.conj(self.amplitudes(g)) * slope).real, axis=(1, 2)
        )
