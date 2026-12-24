"""Export the open channels and the finite material Coulomb coupling on the existing mesh."""

from simulator.job_budget import solver_workers

if __name__ == "__main__":
    from simulator.job_budget import enter
    enter(exclusive=True)


import argparse
import gzip
import json
from math import sqrt
from multiprocessing import get_context
import os
from pathlib import Path
import numpy as np
from scipy.special import spherical_jn, spherical_yn

from ... import angular, generate, readout, scattering
from .. import experiment, isolated
from ..angular_exchange import heldout

ENERGIES = (100.0, 54.4, 50.0, 54.0, 200.0)
RADIUS = 28.0


def weights(grid, radius):
    indices = np.flatnonzero(grid.r == radius)
    if len(indices) != 1 or (indices[0] + 1) % grid.order:
        raise ValueError("The material surface must coincide with an element boundary")
    weights = grid.w.copy()
    weights[grid.r > radius] = 0
    if radius < grid.r[-1]:
        weights[indices[0]] *= 0.5
    return weights


def pair(z):
    return [float(z.real), float(z.imag)]


def outgoing_phase(j, x):
    z = complex(spherical_jn(j, x), spherical_yn(j, x))
    if np.isfinite(z.imag):
        return z / abs(z)
    # At overflow of the irregular solution its real-to-imaginary ratio underflows.
    return -1j


def sector(task, *, compare_old=True):
    n, energy, J, destination = task
    path = destination / f"{energy}-{J}.json"
    grid, target, pot = generate.GRID, generate.TARGET, generate.GREEN
    raw = scattering.partial(
        grid,
        target,
        energy,
        J,
        poisson=pot,
        exchange=J <= 32,
        direct_exchange=J <= 4,
        factorize=generate.FACTORIZE,
    )
    wave = raw["S"].copy()
    wave[:, 0] += 1
    defect = float(np.max(abs(np.sum(abs(wave) ** 2, axis=1) - 1)))
    if not np.isfinite(defect) or defect > 2e-6:
        raise ArithmeticError(f"Flux balance {defect} at {n} states {energy} eV J={J}")
    prior = (
        heldout.HERE / f"data/target{n}-50.json"
        if energy == 50
        else experiment.COLUMNS / f"target{n}.json"
    )
    base = (
        readout.archive(prior)["partials"][str(energy)][str(J)]["columns"]
        if compare_old
        else None
    )
    obs = []
    hidden = []
    opened = []
    incoming = target[0].energy + energy / readout.HARTREE_EV
    for ci, (a, j) in enumerate(raw["channels"]):
        k2 = 2 * (incoming - target[a].energy)
        if k2 <= 0:
            continue
        k = sqrt(k2)
        group = obs if a in generate.LOW else hidden
        group.append((ci, a, j, k))
        opened.append(
            [a, j, *map(pair, wave[:, ci]), pair(outgoing_phase(j, k * RADIUS))]
        )
    difference = 0.0 if compare_old else None
    for (ci, a, j, k), c in zip(obs, base, strict=True) if compare_old else ():

        if (generate.LOW.index(a), j) != tuple(c[:2]):
            raise ValueError("Original detector channels changed")
        for spin in (0, 1):
            difference = max(
                difference, abs(raw["S"][spin, ci] - complex(*c[2 + spin]))
            )
    if compare_old and difference > 3e-7:
        raise ArithmeticError(
            f"Previous column differs by {difference} at {energy} eV J={J}"
        )
    observed = obs[1:]
    w = weights(grid, RADIUS)
    radial = {
        ci: grid.r * sqrt(k) * spherical_jn(j, k * grid.r)
        for ci, _, j, k in obs + hidden
    }
    coupling = []
    for ci, a, j, _ in observed:
        line = []
        for cj, b, i, _ in hidden:
            l1, l2 = target[a].l, target[b].l
            v = np.zeros(len(grid.r))
            for rank in angular.multipoles(l1, j, l2, i):
                c = angular.coulomb(l1, j, l2, i, J, rank)
                if c:
                    v += c * pot.field(a, b, rank)
            line.append(float(-4 * np.dot(w * radial[ci] * radial[cj], v)))
        coupling.append(line)
    result = dict(
        energy=energy,
        J=J,
        open=opened,
        coupling=coupling,
        defect=defect,
        original_column_difference=difference,
    )
    generate.save_json(path, result)


def configuration(n, folder, workers):
    cfg = isolated.configuration(str(n), folder, workers, True)
    cfg.checkpoint = None
    cfg.direct_through = 4
    return cfg


def read_sectors(n, dest, energies, *, compare_old=True):
    grid = generate.GRID
    w = weights(grid, RADIUS)
    # Stored radial orbitals include sqrt(global quadrature weight).
    uniform = grid.r * w / np.sqrt(grid.w) / sqrt(np.dot(w, grid.r**2))
    orbitals = [
        [o.l, o.index, o.energy, float(np.dot(uniform, o.wave)) if o.l == 0 else 0.0]
        for o in generate.TARGET
    ]
    blocks = {}
    for e in energies:
        blocks[str(e)] = {}
        for j in range(113):
            r = json.loads((dest / f"{e}-{j}.json").read_bytes())
            if r.pop("energy") != e or r.pop("J") != j:
                raise ValueError("Mismatched sector")
            if not (
                0 <= r["defect"] <= 2e-6
                and (
                    0 <= r["original_column_difference"] <= 3e-7
                    if compare_old
                    else r["original_column_difference"] is None
                )
            ):
                raise ValueError("Outgoing channel check failed")
            waves = r["open"]
            b = [c for c in waves if c[0] in generate.LOW[1:]]
            h = [c for c in waves if c[0] not in generate.LOW]
            if len(r["coupling"]) != len(b) or any(
                len(row) != len(h) for row in r["coupling"]
            ):
                raise ValueError("Wrong material coupling dimensions")
            blocks[str(e)][str(j)] = r
    return dict(
        states=n,
        radius=RADIUS,
        visible=generate.LOW,
        orbitals=orbitals,
        partials=blocks,
    )


def build(n, folder, workers):
    workers = solver_workers(workers)
    folder.mkdir(exist_ok=True, parents=True)
    dest = folder / f"open-{n}"
    dest.mkdir(exist_ok=True)
    cfg = configuration(n, folder, workers)
    generate.initialize(cfg)
    jobs = [(n, e, j, dest) for e in ENERGIES for j in range(113)]
    pending = [job for job in jobs if not (dest / f"{job[1]}-{job[2]}.json").exists()]
    for _ in generate.map_sectors(sector, pending, workers, mp_context=get_context("fork")):
        pass
    output = folder / f"open{n}.json.gz"
    packed = read_sectors(n, dest, ENERGIES)
    compressed = gzip.compress(
        json.dumps(packed, separators=(",", ":"), allow_nan=False).encode(), mtime=0
    )
    tmp = output.with_suffix(f".{os.getpid()}.tmp")
    tmp.write_bytes(compressed)
    tmp.replace(output)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("states", type=int, choices=(34, 36))
    p.add_argument("folder", type=Path)
    p.add_argument("--workers", type=int, default=5)
    args = p.parse_args()
    build(args.states, args.folder, args.workers)
