"""Inspect, fetch or repeat the recorded parallel parity experiments on Brain."""

import argparse
from collections import Counter
import hashlib
import json
from pathlib import Path
import re
from .client import Client, ROOT
from .data import save

INDEX = ROOT / "repo/continuity/parallel-brain-runs.json"
OUTPUT = ROOT / "build/brain-compute/parallel"


def plans(index):
    """Expand the compact lookup tables in submission order and check the dependency graph."""
    seen = set()
    for group in index["groups"]:
        columns = ["id", *group["parameter_columns"]]
        for values in group["rows"]:
            run = dict(zip(columns, values[: len(columns)], strict=True))
            job = run.pop("id")
            parents = values[len(columns) :]
            if (
                job in seen
                or len(set(parents)) != len(parents)
                or not set(parents) <= seen
            ):
                raise ValueError(f"Invalid dependencies for {job}")
            seen.add(job)
            yield dict(
                id=job,
                recipe=group["recipe"],
                revision=group["revision"],
                parameters=run,
                after=parents,
            )
    if len(seen) != index["attempts"] or index["summary"] not in seen:
        raise ValueError("Incomplete campaign manifest")


def status(client, rows):
    live = {r["id"]: r for r in client.json("/api/overview")["runs"]}
    totals = Counter()
    by_recipe = {}
    for plan in rows:
        job = live[plan["id"]]
        if any(job[k] != plan[k] for k in ("revision", "recipe", "parameters")):
            raise ValueError("Queue and manifest disagree for " + job["id"])
        totals[job["status"]] += 1
        by_recipe.setdefault(job["recipe"], Counter())[job["status"]] += 1
    return dict(total=totals, by_recipe=by_recipe)


def replay(client, rows, tag, revision=None):
    if not re.fullmatch(r"[a-zA-Z0-9._-]{1,80}", tag) or tag in (".", ".."):
        raise ValueError("Use a short alphanumeric replay name")
    if revision and not re.fullmatch(r"[0-9a-f]{40}", revision):
        raise ValueError("Supply the full private Git revision")
    path = OUTPUT / ("replay-" + tag + ".json")
    origin = hashlib.sha256(json.dumps(rows, sort_keys=True).encode()).hexdigest()
    spec = dict(tag=tag, revision=revision, manifest_digest=origin)
    journal = (
        json.loads(path.read_bytes()) if path.exists() else dict(spec=spec, ids={})
    )
    if journal["spec"] != spec:
        raise ValueError("The replay name already identifies another specification")
    ids = journal["ids"]
    for row in rows:
        old = row["id"]
        if old in ids:
            continue
        key = hashlib.sha256(f"{tag}:{origin}:{revision}:{old}".encode()).hexdigest()
        body = dict(
            recipe=row["recipe"],
            parameters=row["parameters"],
            revision=revision or row["revision"],
            after=[ids[p] for p in row["after"]],
            key="parallel-" + key,
        )
        ids[old] = client.json("/api/runs", body)["id"]
        save(path, journal)
    return dict(journal=str(path), accepted=len(ids))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    subs = parser.add_subparsers(dest="action", required=True)
    subs.add_parser("status")
    s = subs.add_parser("fetch", help="Download and verify the combined evidence")
    s.add_argument("id", nargs="?", help="A specific original experiment or score")
    s = subs.add_parser(
        "replay", help="Submit the complete dependency graph under a new name"
    )
    s.add_argument("--tag", required=True)
    s.add_argument("--revision", help="Use one private revision for every recipe")
    args = parser.parse_args()
    index = json.loads(INDEX.read_bytes())
    rows = list(plans(index))
    client = Client()
    if args.action == "status":
        report = status(client, rows)
    elif args.action == "replay":
        report = replay(client, rows, args.tag, args.revision)
    else:
        job = args.id or index["summary"]
        if job not in {r["id"] for r in rows}:
            parser.error("Choose an ID from the campaign manifest")
        report = client.fetch(job)
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
