"""Queue phase-memory forecasts after the corrected g-orbital records complete."""

import json
from pathlib import Path
import subprocess

from .client import Client
from .data import save

JOBS = Path("build/brain-compute/g-return/jobs.json")
ARCHIVE = Path("repo/continuity/hydrogen-backward-ladder-runs.json")
OUT = Path("build/brain-compute/phase-memory/jobs.json")


def main():
    manifest = json.loads(JOBS.read_bytes())
    revision = subprocess.check_output(["git", "rev-parse", "HEAD"], text=True).strip()
    jobs = manifest["jobs"]
    archive = json.loads(ARCHIVE.read_bytes())["brain"]["jobs"]
    parents = [
        jobs[f"{energy:g}-j{j}"]
        for energy in (16.5, 30.0, 50.0, 54.4, 100.0)
        for j in range(3)
    ]
    parents.extend(
        jobs[f"{energy:g}-b{block}"]
        for energy in (16.5, 30.0, 100.0)
        for block in range(14)
    )
    parents.extend(
        archive[f"g2-{energy:g}-b{block}"]
        for energy in (50.0, 54.4)
        for block in range(14)
    )
    client = Client()
    jobs = {}
    for law in ("constant-phase", "transit-phase", "causal-pole"):
        shards = (0,) if law == "constant-phase" else range(4)
        for label in ("hundred", "old-constant"):
            for shard in shards:
                key = f"phase-memory-{revision}-{law}-{label}-{shard}"
                response = client.json(
                    "/api/runs",
                    dict(
                        recipe="hydrogen-phase-memory",
                        revision=revision,
                        parameters=dict(law=law, label=label, shard=shard),
                        after=parents,
                        key=key,
                    ),
                )
                jobs[f"{law}-{label}-{shard}"] = response["id"]
                save(OUT, dict(revision=revision, parents=parents, jobs=jobs))
    print(f"{len(jobs)} jobs recorded in {OUT}")


if __name__ == "__main__":
    main()
