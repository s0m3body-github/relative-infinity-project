"""Common input list for the three matched control experiments."""
from pathlib import Path
from synthesis.consolidation.world.relational.reflector.batch import run, tests

HERE = Path(__file__).parent


def submit(name, parts, inputs, evaluate, review):
    prefix = "agency-relay" + name
    files = [HERE / s for s in ("__init__.py", "protocol.md", "batch.py", *inputs)]
    files.append(Path("rip_queue/studies") / (prefix + ".json"))
    files.extend(Path("rip_queue/recipes") / (prefix + "-" + k + ".json")
                 for k in ("run", "score"))
    run(prefix, ["tests", *parts], files, evaluate, review)
