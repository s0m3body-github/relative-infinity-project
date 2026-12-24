"""Submit a Cartesian product to Brain and verify compact results without resubmitting work."""

import argparse
from collections import Counter
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
import subprocess
from .client import Client, ROOT
from .data import save


def requests(recipe, revision, axes, name):
    if len(revision) != 40 or any(c not in "0123456789abcdef" for c in revision):
        raise ValueError("Choose a full private Git revision")
    keys = list(axes)
    if any(
        not isinstance(axes[k], list)
        or not axes[k]
        or len(set(axes[k])) != len(axes[k])
        for k in keys
    ):
        raise ValueError("Each axis needs distinct parameter choices")
    for combination in product(*(axes[k] for k in keys)):
        params = dict(zip(keys, combination, strict=True))
        identity = json.dumps(
            [name, recipe, revision, params], sort_keys=True, separators=(",", ":")
        )
        yield dict(
            recipe=recipe,
            revision=revision,
            parameters=params,
            key="matrix-" + sha256(identity.encode()).hexdigest(),
        )


def submit(client, path, recipe, revision, axes, name):
    spec = dict(recipe=recipe, revision=revision, axes=axes, name=name)
    journal = (
        json.loads(path.read_bytes()) if path.exists() else dict(spec=spec, runs={})
    )
    if journal["spec"] != spec:
        raise ValueError("This journal belongs to another experiment matrix")
    for req in requests(recipe, revision, axes, name):
        key = req["key"]
        if key not in journal["runs"]:
            job = client.json("/api/runs", req)["id"]
            journal["runs"][key] = dict(id=job, parameters=req["parameters"])
            save(path, journal)
    return len(journal["runs"])


def collect(client, path):
    journal = json.loads(path.read_bytes())
    statuses = Counter()
    spec = journal["spec"]
    for row in journal["runs"].values():
        if "sha256" in row:
            statuses["completed"] += 1
            continue
        run = client.json("/api/runs/" + row["id"])["run"]
        statuses[run["status"]] += 1
        if (run["recipe"], run["revision"], run["parameters"]) != (
            spec["recipe"],
            spec["revision"],
            row["parameters"],
        ):
            raise ValueError(f"Submission identity differs for {row['id']}")
        if run["status"] == "completed":
            fetched = client.fetch(row["id"])
            row.update(sha256=fetched["sha256"], verdict=run["verdict"])
            save(path, journal)
    return dict(statuses)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    subs = parser.add_subparsers(dest="command", required=True)
    s = subs.add_parser("submit")
    s.add_argument("journal", type=Path)
    s.add_argument("recipe")
    s.add_argument("--revision")
    s.add_argument("--name", default="")
    s.add_argument("--axis", action="append", default=[], metavar="NAME=JSON_ARRAY")
    c = subs.add_parser("collect")
    c.add_argument("journal", type=Path)
    a = parser.parse_args()
    client = Client()
    if a.command == "collect":
        print(collect(client, a.journal))
        return
    axes = {}
    for item in a.axis:
        key, sep, values = item.partition("=")
        if not sep or not key or key in axes:
            parser.error("Supply each parameter once as NAME=JSON_ARRAY")
        axes[key] = json.loads(values)
    revision = (
        a.revision
        or subprocess.check_output(
            ["git", "rev-parse", "HEAD"], cwd=ROOT, text=True
        ).strip()
    )
    print(
        submit(client, a.journal, a.recipe, revision, axes, a.name), "attempts recorded"
    )


if __name__ == "__main__":
    main()
