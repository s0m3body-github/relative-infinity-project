"""Shared scheduler adapter for complete interventions and independent checks."""
from pathlib import Path
from synthesis.consolidation.world.relational.reflector.batch import run, tests

D = Path(__file__).parent


def submit(name, parts, inputs, evaluate, review):
    files = [D/p for p in ("__init__.py", "protocol.md", "batch.py", *inputs)]
    files.append(f"rip_queue/studies/{name}.json")
    files.extend(f"rip_queue/recipes/{name}-{mode}.json" for mode in ("run", "score"))
    run(name, ["tests", *parts], files, evaluate, review)
