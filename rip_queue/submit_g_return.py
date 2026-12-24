"""Submit the five energy tests, reusing the completed nested-orbital archive."""

import argparse
import json
from pathlib import Path

from .client import Client
from .data import save
from .g_return import ENERGIES, anchors

REG = Path("repo/continuity/hydrogen-backward-ladder-runs.json")
OUTPUT = Path("build/brain-compute/g-return/jobs.json")


def submit(revision):
    old = json.loads(REG.read_bytes())["brain"]["jobs"]
    http = Client()
    jobs = {}

    def queue(label, recipe, params, after=()):
        body = dict(
            recipe="hydrogen-g-return-" + recipe,
            revision=revision,
            parameters=params,
            key="g-return-" + revision + "-" + label,
        )
        if after:
            body["after"] = list(after)
        run = http.json("/api/runs", body)["id"]
        jobs[label] = run
        save(OUTPUT, dict(revision=revision, jobs=jobs))
        return run

    history = [
        old[f"{m}-{e:g}-j{j}"]
        for e in (50.0, 54.4)
        for m in ("34", "g2")
        for j in range(3)
    ]
    tails = {e: [old[f"g2-{e:g}-b{b}"] for b in range(14)] for e in (50.0, 54.4)}
    queue("archive-54.4", "archive", dict(energy="54.4"), history + tails[54.4])
    for j in (1, 0, 2):
        for e in (54.4, 50.0, 100.0, 16.5, 30.0):
            queue(f"{e:g}-j{j}", "low", dict(energy=f"{e:g}", j=j))
    for e in ENERGIES:
        if e not in tails:
            tails[e] = [
                queue(
                    f"{e:g}-b{b}",
                    "inner" if b < 9 else "outer",
                    dict(model="g2", energy=f"{e:g}", block=b),
                )
                for b in range(14)
            ]
        parents = [
            jobs[f"{v:g}-j{j}"]
            for v in (e, *(v for v, _ in anchors(e)))
            for j in range(3)
        ]
        queue(f"score-{e:g}", "score", dict(energy=f"{e:g}"), parents + tails[e])
    queue(
        "summary",
        "summary",
        {},
        [jobs["archive-54.4"], *(jobs[f"score-{e:g}"] for e in ENERGIES)],
    )
    for prep in ("ideal", "stage-survival"):
        for recipe in ("measurement-replay", "parity-register"):
            label = recipe + "-" + prep
            params = dict(preparation=prep)
            if recipe == "measurement-replay":
                params["case"] = "all"
            jobs[label] = http.json(
                "/api/runs",
                dict(
                    recipe=recipe,
                    revision=revision,
                    parameters=params,
                    key="g-return-" + revision + "-" + label,
                ),
            )["id"]
            save(OUTPUT, dict(revision=revision, jobs=jobs))
    print(f"{len(jobs)} jobs recorded in {OUTPUT}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("revision")
    submit(parser.parse_args().revision)
