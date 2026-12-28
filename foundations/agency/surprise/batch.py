"""Tests and calculations run as peer jobs, followed by a single review."""
from pathlib import Path
from synthesis.consolidation.world.relational.reflector.batch import run, tests


def submit(name, parts, inputs, evaluate, review):
    files = [Path(__file__).parent/p for p in ("__init__.py", "protocol.md", "batch.py", *inputs)]
    files.append(f"rip_queue/studies/agency-{name}.json")
    files.extend(f"rip_queue/recipes/agency-{name}-{mode}.json" for mode in ("run", "score"))
    run("agency-"+name, ["tests", *parts], files, evaluate, review)
