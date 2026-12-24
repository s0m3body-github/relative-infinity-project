"""Reciprocal dipole propagation of the 2s and 2p waves in the added pair encounter."""

from math import sqrt

import numpy as np
from scipy import linalg, sparse
from scipy.sparse.linalg import splu
from scipy.special import spherical_jn

from ... import angular
from ..separated_pair import geometry
from . import distortion
from .radial_wave import outgoing_derivative


def regular(grid, momenta, partials, potential):
    """Return weighted scattered solutions [channel,node,incident] and flux-normalized S."""
    count = len(momenta)
    r = grid.r
    free = np.array(
        [
            sqrt(k) * r * spherical_jn(j, k * r) * np.sqrt(grid.w)
            for k, j in zip(momenta, partials, strict=True)
        ]
    )
    blocks = [[None] * count for _ in momenta]
    for i, (k, j) in enumerate(zip(momenta, partials, strict=True)):
        diag = (potential[i, i] + j * (j + 1) / (2 * r * r) - k * k / 2).astype(complex)
        diag[-1] -= outgoing_derivative(j, k, r[-1]) / (2 * grid.w[-1])
        blocks[i][i] = grid.kinetic + sparse.diags(diag)
        for h in range(i):
            blocks[h][i] = blocks[i][h] = sparse.diags(potential[i, h])
    source = np.einsum("icr,cr->irc", potential, free)
    solver = splu(sparse.bmat(blocks, format="csc"))
    scattered = solver.solve(-source.reshape(-1, count)).reshape(count, len(r), count)
    total = scattered.copy()
    for i, wave in enumerate(free):
        total[i, :, i] += wave
    smatrix = np.eye(count) - 4j * np.einsum("ira,irb->ab", source, total)
    return scattered, smatrix


class Kernel(distortion.Kernel):
    def __init__(self, states, energy, distance, orders, *, mesh, coupling=1):
        self.coupling = coupling
        super().__init__(states, energy, distance, orders, "channel", mesh, True)
        self.max_reciprocity = self.max_flux = self.max_conversion = 0.0

    def channel_potentials(self, poisson):
        self.pair = [
            next(i for i, o in enumerate(self.atom) if (o.l, o.index) == key)
            for key in ((0, 1), (1, 0))
        ]
        self.dipole = poisson.field(*self.pair, 1)
        return super().channel_potentials(poisson)

    def products_at_separation(self, total_j, labels):
        # The analytic incoming regular wave belongs only to its own asymptotic channel.
        count = len(labels)
        v = np.zeros((count, count, len(self.grid.r)))
        for i, (a, ell) in enumerate(labels):
            v[i, i] = self.potentials[a]
            for h, (b, other) in enumerate(labels[:i]):
                if a != b:
                    angular_part = angular.coulomb(
                        self.atom[a].l, ell, self.atom[b].l, other, total_j, 1
                    )
                    v[i, h] = v[h, i] = self.coupling * angular_part * self.dipole
        scattered, smatrix = regular(
            self.grid, [self.k[a] for a, _ in labels], [ell for _, ell in labels], v
        )
        reciprocity = np.max(abs(smatrix - smatrix.T))
        defect = np.max(abs(smatrix.conj().T @ smatrix - np.eye(count)))
        if not np.isfinite(smatrix).all() or max(reciprocity, defect) > 2e-6:
            raise ArithmeticError(
                f"Exit matching failed at J={total_j}: {reciprocity}, {defect}"
            )
        self.max_reciprocity = max(self.max_reciprocity, float(reciprocity))
        self.max_flux = max(self.max_flux, float(defect))
        self.max_conversion = max(
            self.max_conversion,
            float(np.max(abs(smatrix - np.diag(smatrix.diagonal())))),
        )
        # A regular solution of a real potential obeys W = W* S in a flux basis.
        # Project the two numerical evaluations just as the scalar solver takes its real standing wave.
        unitary, _ = linalg.polar(smatrix)
        result = []
        for reverse in (False, True):
            radius = self.r if reverse else self.s
            project = self.project[int(not reverse)]
            products = []
            for i, (a, ell) in enumerate(labels):
                wave = (project @ scattered[i]).T
                wave[i] += sqrt(self.k[a]) * spherical_jn(ell, self.k[a] * radius)
                wave = (wave + unitary.T @ wave.conj()) / 2
                products.append(wave * self.orbitals[int(reverse)][a] * np.sqrt(self.w))
            result.append(
                np.array(products)
            )  # internal, asymptotic, pair quadrature node
        return result

    def matrices(self, total_j, labels):
        selected = [i for i, (a, _) in enumerate(labels) if a in self.pair]
        mixed = self.products_at_separation(total_j, [labels[i] for i in selected])
        # Each asymptotic column gets all of its internal angular components before squaring.
        diagonal = []
        for reverse in (False, True):
            products = np.array([self.product(a, ell, reverse) for a, ell in labels])
            diagonal.append(
                products * np.array([self.phases[key] for key in labels])[:, None]
            )
        direct = np.zeros((len(labels), len(labels)), complex)
        exchange = np.zeros_like(direct)
        lmax = max(self.atom[a].l for a, _ in labels)
        for m in range(min(lmax, total_j) + 1):
            factors = np.zeros((len(labels), len(self.r)))
            swapped = np.zeros_like(factors)
            for i, (a, ell) in enumerate(labels):
                l = self.atom[a].l
                if m <= l:
                    factors[i] = geometry.body_coefficient(
                        l, ell, total_j, m, False
                    ) * self.harmonic(l, m)
                if m <= ell:
                    swapped[i] = geometry.body_coefficient(
                        l, ell, total_j, m, True
                    ) * self.harmonic(ell, m)
            forward, backward, interchanged = (
                factors * diagonal[0],
                factors * diagonal[1],
                swapped * diagonal[1],
            )
            for output, angles, products in (
                (forward, factors, mixed[0]),
                (backward, factors, mixed[1]),
                (interchanged, swapped, mixed[1]),
            ):
                output[selected] = np.einsum("ir,iar->ar", angles[selected], products)
            weight = (1 if m == 0 else 2) / (2 * total_j + 1)
            direct += (
                weight / 2 * (forward @ forward.conj().T + backward @ backward.conj().T)
            )
            cross = forward @ interchanged.conj().T
            exchange += weight / 2 * (cross + cross.conj().T)
        return direct + exchange, direct - exchange
