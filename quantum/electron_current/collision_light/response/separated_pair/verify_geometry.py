"""Cross-check the interchange shortcut, zero-distance limit, finite interpolation and refined projection."""

import numpy as np
from ... import generate, readout
from ..pair_contact import model
from ..spectral_target import reduce
from . import geometry, material as m


def explicit(kernel, J, labels):
    """Sum absolute squares over every magnetic index in one common body frame."""
    results = [np.zeros((len(labels), len(labels))) for _ in range(2)]
    for mag in range(J + 1):
        first = []
        second = []
        for a, j in labels:
            l = kernel.atom[a].l
            direct = (
                geometry.body_coefficient(l, j, J, mag, False) * kernel.harmonic(l, mag)
                if mag <= l
                else 0.0
            )
            swapped = (
                geometry.body_coefficient(l, j, J, mag, True) * kernel.harmonic(j, mag)
                if mag <= j
                else 0.0
            )
            first.append(direct * kernel.product(a, j, False))
            second.append(swapped * kernel.product(a, j, True))
        if first:
            # At any quadrature node one channel must obey the elementary two-path identity.
            f, b = first[0], second[0]
            partition = geometry.exchange_average(f * f, b * b, f * b)
            if (
                max(
                    float(np.max(abs(r - (f + (-1) ** spin * b) ** 2 / 2)))
                    for spin, r in enumerate(partition)
                )
                > 1e-13
            ):
                raise ArithmeticError("Unnormalized spin paths")
        for spin in (0, 1):
            amplitudes = np.asarray(first) + (-1) ** spin * np.asarray(second)
            results[spin] += (
                (1 if mag == 0 else 2) * (amplitudes @ amplitudes.T) / (2 * (2 * J + 1))
            )
    return results


def run():
    _, direct, data = reduce.load(34, 40, 54.4, m.source(34, 54.4))
    old = model.sectors(data, direct)
    orig = m.Kernel(generate.TARGET, 54.4, 0.0, m.PRIMARY)
    shell = m.Kernel(generate.TARGET, 54.4, 1.0, m.PRIMARY)
    for r, s, x in zip(shell.r, shell.s, shell.cosine, strict=True):
        if abs(geometry.direction_cosine(r, s, 1.0) - x) > 1e-12:
            raise ArithmeticError("The pair shell has invalid triangle geometry")
    errors = {}
    for J in (0, 1, 3, 7, 17, 40):
        sec = old[J]
        singlet, triplet = orig.matrices(J, sec.labels)
        gram = (sec.vectors * sec.eigen) @ sec.vectors.T
        err = float(np.max(abs(singlet - gram)))
        node = float(np.max(abs(triplet)))
        a = shell.matrices(J, sec.labels)
        b = explicit(shell, J, sec.labels)
        same = max(float(np.max(abs(u - v))) for u, v in zip(a, b, strict=True))
        errors[J] = dict(coincident=err, triplet_node=node, explicit_magnetic_sum=same)
        if max(err, node, same) > 1e-12:
            raise ArithmeticError(f"Geometry verification failed at J={J}: {errors[J]}")
    values = {}
    for key in ("d1-r8-a6", "d1-r12-a10"):
        d = readout.archive(m.DATA / f"n34-54.4-{key}.json")["laws"]["separated"]
        f = readout.archive(m.DATA / f"fit-{key}.json")["primary"]
        values[key] = dict(
            strength=f["strength"],
            loss=f["objective"],
            total=d["totals"]["224"]["2p"],
            forward=d["low"]["10"]["two_p"],
            backward=d["low"]["100"]["excitation"],
        )
    return dict(
        blocks=errors,
        quadratures=values,
        largest_zero_triplet=max(v["triplet_node"] for v in errors.values()),
    )


if __name__ == "__main__":
    generate.save_json(m.DATA / "geometry-check.json", run())
