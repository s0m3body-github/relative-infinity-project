"""Resolve a finite two-electron interaction inside the Coulomb collision."""

from simulator.job_budget import solver_workers, enter

if __name__ == "__main__":
    enter(exclusive=True)

import argparse
from concurrent.futures import ProcessPoolExecutor
from itertools import product
from pathlib import Path
import os
import time
import numpy as np
from quantum.electron_current.collision_light import generate, readout, scattering
from quantum.electron_current.collision_light.response.spectral_target import solve
from .pair_matrix import change

ROOT = Path("build/brain-compute/approach-b544bcd")
CENTERS = (1.5, 2.5, 3.5, 4.5, 6.0, 8.0)
BEAMS = (100.0, 54.4, 50.0, 54.0, 16.5, 30.0)
SPIN = (57.0, 77.0, 107.0, 147.0, 197.0)


def columns(atom, j, nr, spec):
    """Both exchange projections of each ordered radial pair, in coupled channels."""
    channels = scattering.channel_list(atom, j)
    p = np.zeros((2, len(channels), nr, len(spec)))
    for k, (a, b, u, v) in enumerate(spec):
        if not abs(a - b) <= j <= a + b or (a + b - j) % 2:
            raise ValueError("Invalid pair parity or angular momentum")
        u, v = u[:nr], v[:nr]
        for c, (i, l) in enumerate(channels):
            o = atom[i]
            if (o.l, l) == (a, b):
                p[:, c, :, k] += (o.wave[:nr] @ u) * v
            if (o.l, l) == (b, a):
                p[0, c, :, k] += (o.wave[:nr] @ v) * u
                p[1, c, :, k] -= (o.wave[:nr] @ v) * u
    return p.reshape(2, -1, len(spec))


def packets(grid, atom, j, nr):
    """Real compact radial packets. The singlet and triplet use the same positions."""
    if j < 1:
        raise ValueError("These three branches require J >= 1")

    def packet(r):
        z = np.maximum(0.0, 1 - (grid.r - r) ** 2) ** 2 * np.sqrt(grid.w)
        if not np.any(z) or np.any(z[nr:]):
            raise ValueError("Packet outside the interacting grid")
        return z / np.linalg.norm(z)

    spec = []
    for core in (True, False):
        for r in CENTERS:
            u, v = packet(1.0 if core else r), packet(r)
            for a, b in [(0, j), (1, j - 1), (1, j + 1)]:
                spec.append((a, b, u, v))
    return columns(atom, j, nr, spec)


def name(n, e, j):
    return f"n{n}-{e:g}-j{j}.npz"


def compute(job):
    root, n, e, j = job
    path = root / name(n, e, j)
    if path.exists():
        with np.load(path, allow_pickle=False) as f:
            if (f["n"], f["energy"], f["j"]) != (n, e, j) or not np.isfinite(
                f["green"]
            ).all():
                raise ValueError("Wrong checkpoint")
        return f"reused {path.name}"
    started = time.monotonic()
    cfg = solve.configuration(n, 40, Path("."))
    generate.initialize(cfg)
    grid, atom, pot = generate.GRID, generate.TARGET, generate.GREEN
    p = packets(grid, atom, j, pot.ncut)
    raw = scattering.partial(
        grid,
        atom,
        e,
        j,
        poisson=pot,
        factorize=generate.FACTORIZE,
        direct_exchange=True,
        pair_probes=p,
    )
    total = atom[0].energy + e / readout.HARTREE_EV
    opened = [k for k, (i, l) in enumerate(raw["channels"]) if atom[i].energy < total]
    labels = [raw["channels"][i] for i in opened]
    ground = raw["S"][:, opened].copy()
    ground[:, 0] += 1
    base_defect = max(abs((abs(ground) ** 2).sum(axis=1) - 1))
    response = raw["pair_response"]
    green, incident, outgoing = (
        np.array([r[k] for r in response]) for k in ("green", "incident", "outgoing")
    )
    symmetry = np.max(abs(green - green.transpose(0, 2, 1)))
    test = np.diag(np.linspace(-0.11, 0.16, p.shape[-1]))
    new = ground + np.array([change(r, test)[opened] for r in response])
    loaded_defect = max(abs((abs(new) ** 2).sum(axis=1) - 1))
    if (
        not np.isfinite([symmetry, loaded_defect, base_defect]).all()
        or max(symmetry, loaded_defect, base_defect) > 1e-7
    ):
        raise ArithmeticError(
            f"Unbalanced block {path.name}: {symmetry}, {loaded_defect}, {base_defect}"
        )
    temp = path.with_suffix(f".{os.getpid()}.tmp")
    with temp.open("xb") as stream:
        np.savez_compressed(
            stream,
            n=n,
            energy=e,
            j=j,
            labels=labels,
            visible=generate.LOW,
            orbitals=[[o.l, o.index, o.energy] for o in atom],
            start=ground,
            green=green,
            incident=incident,
            outgoing=outgoing[:, opened],
            symmetry=symmetry,
            loaded_defect=loaded_defect,
            base_defect=base_defect,
        )
    temp.replace(path)
    return f"{path.name} {p.shape[1]} inner rows, {time.monotonic()-started:.1f} s, defects {base_defect:.3g} {loaded_defect:.3g} {symmetry:.3g}"


def tasks(group, shard):
    if group == "peak":
        n = (34, 36)[shard]
        return [(n, e, 8) for e in (54.51, 54.48, 54.54, 54.57)] + [
            (n, 54.51, j) for j in range(7, 2, -1)
        ]
    if group == "small":
        cases = product((*BEAMS[:-1], *SPIN), (12,))
    elif group == "main":
        cases = product(BEAMS, (34, 36))
    elif group == "spin":
        cases = [*product(SPIN, (34, 36)), (55.4, 34), (58.6, 34)]
    else:
        raise ValueError(group)
    return [(n, e, j) for e, n in cases for j in range(3 + shard, 13, 2)]


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("group", choices=["small", "main", "spin", "peak"])
    parser.add_argument("shard", type=int, choices=(0, 1))
    parser.add_argument("workers", type=int)
    args = parser.parse_args()
    args.output.mkdir(exist_ok=True, parents=True)
    jobs = [(args.output, *item) for item in tasks(args.group, args.shard)]
    with ProcessPoolExecutor(max_workers=solver_workers(args.workers)) as pool:
        for i, s in enumerate(pool.map(compute, jobs)):
            print(f"{i+1}/{len(jobs)} {s}", flush=True)
