"""Resume saved scattering sectors serially. Listing a schedule never launches a solver."""

import argparse
from datetime import datetime, timezone
import fcntl
import hashlib
import json
import os
from pathlib import Path
import subprocess

WORK = Path("build/hydrogen-distorted-return")
PYTHON = Path("build/hydrogen-collision-response/env/bin/python")
SOLVER = "quantum.electron_current.collision_light.response.spectral_target.solve"
CENTRES = (57.0, 77.0, 107.0, 147.0, 197.0)
EDGES = (55.4, 58.6)
ORIGINAL = [(n, e) for n in (34, 12) for e in CENTRES]
CONTROLS = [(36, e) for e in CENTRES] + [(34, e) for e in EDGES]
# The budget applies to one sparse factorization process and all its BLAS threads.
ADDRESS_BYTES = 12 * 1024**3


def missing(n, energy):
    folder = WORK / "collision" / f"n{n}-r40"
    return [j for j in range(113) if not (folder / f"{energy}-{j}.json").is_file()]


def verify_existing(n, energy, hashes):
    folder = WORK / "collision" / f"n{n}-r40"
    for j in range(113):
        file = folder / f"{energy}-{j}.json"
        if not file.exists():
            continue
        if original := hashes.get(str(file)):
            with file.open("rb") as stream:
                if hashlib.file_digest(stream, "sha256").hexdigest() != original:
                    raise ValueError(f"{file} differs from its recovery checksum")
        else:
            # A previous serial restart may already have saved this sector atomically.
            row = json.loads(file.read_bytes())
            if (
                row["energy"] != energy
                or row["J"] != j
                or not 0 <= row["defect"] <= 2e-6
            ):
                raise ValueError(f"Unrecognised checkpoint {file}")


def execute(plan, listing):
    inventory = json.loads((WORK / "recovery-inventory.json").read_bytes())
    needs = [(n, e, missing(n, e)) for n, e in plan]
    for n, e, js in needs:
        if inventory["groups"][str(n)][str(e)]["invalid"]:
            raise ValueError(
                f"{n} orbitals at {e:g} eV has invalid saved files; inspect the inventory"
            )
        print(
            f"{n} orbitals, {e:g} eV, {len(js)} missing"
            + (f" (J = {', '.join(map(str,js))})" if 0 < len(js) <= 8 else ""),
            flush=True,
        )
    if listing or not any(js for n, e, js in needs):
        return
    env = dict(
        os.environ,
        OPENBLAS_NUM_THREADS="1",
        OMP_NUM_THREADS="1",
        MKL_NUM_THREADS="1",
        BLIS_NUM_THREADS="1",
        NUMEXPR_NUM_THREADS="1",
    )
    with (WORK / "sector-restart.lock").open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        for n, e, _ in needs:
            js = missing(n, e)
            if not js:
                continue
            verify_existing(n, e, inventory["sha256"])
            command = [
                "prlimit",
                f"--as={ADDRESS_BYTES}",
                "--",
                str(PYTHON),
                "-m",
                SOLVER,
                str(n),
                str(e),
                "--directory",
                str(WORK / "collision"),
                "--first",
                str(min(js)),
                "--last",
                str(max(js)),
                "--workers",
                "1",
            ]
            with (WORK / f"resume-{n}-{e:g}.log").open("a") as log:
                print(
                    datetime.now(timezone.utc).isoformat(),
                    *command,
                    file=log,
                    flush=True,
                )
                subprocess.run(
                    command, env=env, stdout=log, stderr=subprocess.STDOUT, check=True
                )


def batch(plan):
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument(
        "--list", action="store_true", help="inspect existing files without solving"
    )
    execute(plan, p.parse_args().list)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("states", type=int, choices=(12, 34, 36))
    p.add_argument("energy", type=float)
    p.add_argument("--list", action="store_true")
    args = p.parse_args()
    pair = (args.states, args.energy)
    if pair not in ORIGINAL + CONTROLS:
        p.error("This setting was outside the interrupted collision schedule")
    execute([pair], args.list)
