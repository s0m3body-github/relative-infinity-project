"""Submit the joint calibration, frozen transfers and direct open-channel checks."""

from concurrent.futures import ThreadPoolExecutor
import itertools
import json
from pathlib import Path
import subprocess
import sys

from .client import Client
from .data import save
from .shape_panel import CAPS, FAMILIES, SHARDS


def main(revision, out):
    if subprocess.check_output(["git", "rev-parse", revision], text=True).strip() != revision:
        raise ValueError("Supply the full campaign revision")
    source = json.loads(Path("repo/continuity/matrix-exchange-runs.json").read_bytes())["groups"]
    detectors = source["matrix-detectors"]["jobs"]
    waves = source["matrix-waves"]["jobs"]
    manifest = json.loads(out.read_bytes()) if out.exists() else dict(revision=revision, jobs={})
    if manifest["revision"] != revision:
        raise ValueError("Receipt belongs to another revision")
    jobs = manifest["jobs"]

    def stage(specs):
        def submit(item):
            key, recipe, params, after = item
            job = Client().json("/api/runs", dict(recipe=recipe, revision=revision,
                                parameters=params, after=after, key=f"shape-{revision}-{key}"))
            return key, job["id"]
        with ThreadPoolExecutor(max_workers=5) as pool:
            for key, run in pool.map(submit, [s for s in specs if s[0] not in jobs]):
                jobs[key] = run
                save(out, manifest)
        print(f"{len(jobs)} accepted", flush=True)

    groups = list(itertools.product(FAMILIES, CAPS))
    inputs = [detectors["matrix-det-" + m + "-54.4"] for m in ("34", "36")]
    stage([(f"fit-{f}-{c}-{b}", "hydrogen-shape-fit", dict(family=f, cap=str(c), shard=b), inputs)
           for b in range(SHARDS) for f, c in groups])
    stage([(f"freeze-{f}-{c}", "hydrogen-shape-freeze", dict(family=f, cap=str(c)),
            [jobs[f"fit-{f}-{c}-{b}"] for b in range(SHARDS)]) for f, c in groups])
    stage([("nominate", "hydrogen-shape-nominate", {}, [jobs[f"freeze-{f}-{c}"] for f, c in groups])])
    tests, direct, read = [], [], []
    for key, packet in detectors.items():
        m, e = key.removeprefix("matrix-det-").split("-")
        tests.append((f"transfer-{m}-{e}", "hydrogen-shape-transfer", dict(model=m, energy=e),
                      [jobs["nominate"], packet]))
        if e != "54.4" and (m not in ("34", "36") or e not in ("50", "100")):
            continue
        p = dict(source="shape-joint", model=m, energy=e)
        ids = []
        for j in range(3):
            suffix = "-small" if m == "12" else "-large" if j == 2 and m in ("angular", "radial") else ""
            name = f"direct-{m}-{e}-{j}"
            direct.append((name, "hydrogen-matrix-witness" + suffix, dict(p, action="direct", j=j),
                           [jobs["nominate"], waves[f"matrix-{m}-{e}-{j}"]]))
            ids.append(name)
        read.append((f"read-{m}-{e}", dict(p, action="score"), packet, ids))
    stage(tests + direct)
    stage([(key, "hydrogen-matrix-witness-score", p, [packet, *[jobs[i] for i in ids]])
           for key, p, packet, ids in read])


if __name__ == "__main__":
    main(sys.argv[1], Path(sys.argv[2]))
