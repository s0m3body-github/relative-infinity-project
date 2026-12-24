"""Generate on-shell scattering columns and the common hydrogen target for offline observable replay."""

from simulator.job_budget import in_container, solver_workers

if __name__ == "__main__":
    from simulator.job_budget import enter
    enter(exclusive=True)


import argparse
from concurrent.futures import ProcessPoolExecutor
from hashlib import sha256
from itertools import product
import json
from math import isfinite
import os
from pathlib import Path
import numpy as np
from .radial import mesh, target, Coulomb
from .scattering import partial, splu


def controls(settings):
    return {
        k: v
        for k, v in vars(settings).items()
        if k
        not in (
            "out",
            "workers",
            "checkpoint",
            "direct_through",
            "worker_batch",
            "umfpack",
        )
    }


def checkpoint_directory(settings):
    if getattr(settings, "checkpoint", None) is None:
        return None
    key = sha256(json.dumps(controls(settings), sort_keys=True).encode()).hexdigest()
    return settings.checkpoint / key


def initialize(settings):
    global GRID, TARGET, GREEN, LOW, EXCHANGE_THROUGH, CHECKPOINT, DIRECT_THROUGH, FACTORIZE
    FACTORIZE = splu
    if getattr(settings, "umfpack", False):
        from .factorization import UMFPACK

        FACTORIZE = UMFPACK
    DIRECT_THROUGH = getattr(settings, "direct_through", -1)
    CHECKPOINT = checkpoint_directory(settings)
    if CHECKPOINT is not None:
        CHECKPOINT.mkdir(parents=True, exist_ok=True)
    GRID = mesh(settings.radius, settings.step, settings.order)
    TARGET = target(GRID, settings.counts, settings.inner, settings.scale,
                    bound_shell=getattr(settings, "bound_shell", 2),
                    bound_radius=getattr(settings, "bound_radius", None),
                    scalar_response=getattr(settings, "scalar_response", False))
    GREEN = Coulomb(GRID, TARGET)
    LOW = [
        next(i for i, o in enumerate(TARGET) if (o.l, o.index) == key)
        for key in [(0, 0), (0, 1), (1, 0)]
    ]
    EXCHANGE_THROUGH = (
        -1
        if settings.no_exchange
        else (
            settings.exchange_through
            if settings.exchange_through is not None
            else settings.lmax
        )
    )


def checkpoint_row(path, energy, angular):
    try:
        row = json.loads(path.read_bytes())
        key, index, values, flux, count = row
        if (
            key == str(energy)
            and index == angular
            and values
            and count >= 0
            and 0 <= flux <= 2e-6
            and all(isfinite(v) for _, _, a, b, born in values for v in (*a, *b, born))
        ):
            return row
    except (FileNotFoundError, UnicodeDecodeError, ValueError, TypeError):
        pass
    return None


def save_json(path, value):
    temporary = path.with_suffix(f".{os.getpid()}.tmp")
    with temporary.open("w") as stream:
        json.dump(value, stream, separators=(",", ":"), allow_nan=False)
        stream.write("\n")
        stream.flush()
        os.fsync(stream.fileno())
    temporary.replace(path)


def solve(item):
    energy, L = item
    if CHECKPOINT is not None:
        path = CHECKPOINT / f"{energy}-{L}.json"
        saved = checkpoint_row(path, energy, L)
        if saved is not None:
            return saved
    row = partial(
        GRID,
        TARGET,
        energy,
        L,
        poisson=GREEN,
        exchange=L <= EXCHANGE_THROUGH,
        direct_exchange=L <= DIRECT_THROUGH,
        factorize=FACTORIZE,
    )
    values = []
    for c, (a, j) in enumerate(row["channels"]):
        if a in LOW:
            spins = [[float(z.real), float(z.imag)] for z in row["S"][:, c]]
            born = row["born"][c]
            values.append([LOW.index(a), j, *spins, float(born.imag)])
    outgoing = row["S"].copy()
    outgoing[:, 0] += 1
    norm = (abs(outgoing) ** 2).sum(1)
    if not np.all(np.isfinite(norm)) or max(abs(norm - 1)) > 2e-6:
        raise ArithmeticError(f"Flux balance {norm} at energy {energy}, L={L}")
    result = str(energy), L, values, float(max(abs(norm - 1))), max(row["iterations"])
    if CHECKPOINT is not None:
        save_json(path, result)
    return result


def low_target(radius):
    """Ground and detected lower-state overlap integrals over their full support."""
    u = TARGET[LOW[0]].wave
    compact = np.flatnonzero(GRID.r < radius)
    return dict(
        spectrum=[[o.l, o.index, o.energy] for o in TARGET],
        edge=GRID.r[compact].tolist(),
        overlaps=[(u * TARGET[a].wave)[compact].tolist() for a in LOW],
        energies=[TARGET[a].energy for a in LOW],
        dipole=float((u * GRID.r) @ TARGET[LOW[2]].wave),
    )


def map_sectors(function, jobs, workers, **pool_options):
    # Keep the factorization in the process holding the container reservation.
    # An interrupted launcher then cannot leave a solver running without a lock.
    if workers == 1 and in_container():
        yield from map(function, jobs)
        return
    with ProcessPoolExecutor(max_workers=workers, **pool_options) as pool:
        yield from pool.map(function, jobs, chunksize=1)


def generate(settings):
    workers = solver_workers(settings.workers)
    initialize(settings)
    energies = settings.energies
    items = list(product(energies, range(settings.first_l, settings.lmax + 1)))
    results = {str(energy): {} for energy in energies}
    batch = (getattr(settings, "worker_batch", None) or len(items)) * workers
    for start in range(0, len(items), batch):
        for energy, L, values, error, count in map_sectors(
            solve, items[start : start + batch], workers,
            initializer=initialize, initargs=(settings,)
        ):
            results[energy][L] = dict(columns=values, flux_error=error, iterations=count)
            if L <= EXCHANGE_THROUGH and count == 0:
                results[energy][L]["factorization"] = "direct inner Schur complement"
    radius = max(settings.inner, getattr(settings, "bound_radius", None) or settings.inner)
    target_info = low_target(radius)
    args = controls(settings)
    archive = dict(settings=args, target=target_info, partials=results)
    settings.out.parent.mkdir(parents=True, exist_ok=True)
    save_json(settings.out, archive)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument(
        "--counts", type=lambda x: tuple(map(int, x.split(","))), default=(2, 1)
    )
    p.add_argument("--radius", type=float, default=60)
    p.add_argument("--step", type=float, default=2)
    p.add_argument("--order", type=int, default=9)
    p.add_argument("--inner", type=float, default=28)
    p.add_argument("--scale", type=float, default=1)
    p.add_argument("--lmax", type=int, default=18)
    p.add_argument("--first-l", type=int, default=0)
    p.add_argument("--exchange-through", type=int)
    p.add_argument("--workers", type=int, default=4)
    p.add_argument(
        "--checkpoint",
        type=Path,
        help="Reuse completed partial waves from this run directory",
    )
    p.add_argument(
        "--direct-through",
        type=int,
        default=-1,
        help="Directly factorize exchange through this total angular momentum",
    )
    p.add_argument(
        "--worker-batch", type=int, help="Restart workers after this many partial waves"
    )
    p.add_argument(
        "--umfpack",
        action="store_true",
        help="Use the optional CVXOPT SuiteSparse solver",
    )
    p.add_argument("--no-exchange", action="store_true")
    p.add_argument(
        "--energies",
        type=lambda x: tuple(map(float, x.split(","))),
        default=(54.0, 54.4, 100.0, 200.0),
    )
    p.add_argument("--out", required=True, type=Path)
    generate(p.parse_args())
