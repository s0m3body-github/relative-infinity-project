"""Resume the fixed production runs one independent energy/partial-wave process at a time."""

import argparse
from concurrent.futures import ThreadPoolExecutor
from itertools import product
import json
from pathlib import Path
import subprocess
import sys
from types import SimpleNamespace
from simulator import job_budget

RUNS = {
    "34": ((10, 9, 8, 7), (100.0, 200.0), 3),
    "34-low": ((10, 9, 8, 7), (54.0, 54.4), 3),
    "34-50": ((10, 9, 8, 7), (50.0,), 3),
    "34-bracket50": ((10, 9, 8, 7), (49.9, 50.1), 3),
    "36": ((13, 12, 11), (100.0, 200.0), 3),
    "36-low": ((13, 12, 11), (54.0, 54.4), 3),
    "36-50": ((13, 12, 11), (50.0,), 3),
    "gun": ((8, 7, 5, 4), (99.7, 100.3, 199.7, 200.3), 2),
}


def configuration(name, folder, workers, umfpack):
    counts, energies, direct = RUNS[name]
    return SimpleNamespace(
        counts=counts,
        energies=energies,
        radius=120.0,
        step=2,
        order=10,
        inner=28,
        scale=1,
        lmax=112,
        first_l=0,
        exchange_through=32,
        no_exchange=False,
        workers=workers,
        direct_through=direct,
        umfpack=umfpack,
        worker_batch=None,
        checkpoint=folder / f"checkpoint-{name}",
        out=folder / ("gun-lines.json" if name == "gun" else f"target{name}.json"),
    )


def run(args):
    if args.workers < 1:
        raise ValueError("A positive solver worker count is required")
    if args.one is not None:
        job_budget.enter(exclusive=True)
    else:
        job_budget.limit_native_threads()
    from .. import generate

    cfg = configuration(args.name, args.folder, args.workers, args.backend == "umfpack")
    if args.direct_through is not None:
        cfg.direct_through = args.direct_through
    if args.one is not None:
        energy, J = args.one
        generate.initialize(cfg)
        generate.solve((float(energy), int(J)))
        return
    directory = generate.checkpoint_directory(cfg)
    pending = [
        (e, j)
        for e, j in product(cfg.energies, range(113))
        if generate.checkpoint_row(directory / f"{e}-{j}.json", e, j) is None
    ]
    if args.reverse:
        pending.reverse()

    def complete(job):
        energy, J = job
        command = [
            sys.executable,
            "-m",
            "quantum.electron_current.collision_light.response.isolated",
            args.name,
            str(args.folder),
            "--one",
            str(energy),
            str(J),
            "--direct-through",
            str(cfg.direct_through),
        ]
        for backend in (
            args.backend,
            "superlu" if args.backend == "umfpack" else "umfpack",
            args.backend,
        ):
            result = subprocess.run(
                command + ["--backend", backend], capture_output=True
            )
            if result.returncode == 0:
                return
            print(
                f"{energy} eV J={J} {backend} returned {result.returncode}", flush=True
            )
            if result.stderr:
                print(result.stderr.decode(errors="replace")[-500:], flush=True)
        raise ArithmeticError(f"Unsolved partial wave {job}")

    with ThreadPoolExecutor(
        max_workers=1 if job_budget.in_container() else args.workers
    ) as pool:
        list(pool.map(complete, pending))
    # Every energy and total angular momentum must now be present.
    assert all(
        generate.checkpoint_row(directory / f"{e}-{j}.json", e, j) is not None
        for e, j in product(cfg.energies, range(113))
    )
    generate.generate(cfg)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("name", choices=RUNS)
    p.add_argument("folder", type=Path)
    p.add_argument("--workers", type=int, default=3)
    p.add_argument(
        "--reverse",
        action="store_true",
        help="Resume from the last energy and partial wave",
    )
    p.add_argument(
        "--direct-through",
        type=int,
        help="Use the direct two-spin solve through this partial wave",
    )
    p.add_argument("--one", nargs=2, metavar=("ENERGY", "J"))
    p.add_argument("--backend", choices=["umfpack", "superlu"], default="umfpack")
    run(p.parse_args())
