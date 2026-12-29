"""Pin every study input and require a dependent reduction of every part."""
from pathlib import Path
from synthesis.consolidation.world.relational.reflector.batch import run, tests

ROOT = Path(__file__).parent


def submit(name, parts, files, evaluate, review):
    prefix = "agency-"+name
    inputs = [ROOT / s for s in ("__init__.py","protocol.md","packet.py",*files)]
    inputs += [Path("rip_queue/studies") / (prefix+".json")]
    inputs += [Path("rip_queue/recipes") / (prefix+"-"+kind+".json") for kind in ("run","score")]
    run(prefix, ["tests", *parts], inputs, evaluate, review)
