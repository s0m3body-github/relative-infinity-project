"""Check source identity on each arm and require the complete registered grid."""
from pathlib import Path
from synthesis.consolidation.world.relational.reflector.batch import run, tests

ROOT = Path(__file__).parent


def submit(name, parts, inputs, evaluate, review):
    prefix = "agency-"+name
    files = [ROOT / s for s in ("__init__.py","protocol.md","delays.md","batch.py",*inputs)]
    files.append(Path("rip_queue/studies") / (prefix+".json"))
    files.extend(Path("rip_queue/recipes") / (prefix+"-"+k+".json") for k in ("run","score"))
    run(prefix, ["tests", *parts], files, evaluate, review)
