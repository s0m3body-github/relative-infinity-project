"""Submit the registered partitions and reject an inconsistent manifest."""
import json
from pathlib import Path
from synthesis.consolidation.world.relational.reflector.batch import run, tests

ROOT = Path(__file__).parent


def submit(name, parts, inputs, evaluate, review):
    prefix = "agency-counting"+name
    labels = ["tests", *parts]
    files = [ROOT / s for s in ("__init__.py","protocol.md","batch.py",*inputs)]
    study = Path("rip_queue/studies") / (prefix+".json")
    recipe = Path("rip_queue/recipes") / (prefix+"-run.json")
    if (json.loads(study.read_text())["stages"][0]["grid"]["part"] != labels or
            json.loads(recipe.read_text())["parameters"]["part"]["choices"] != labels):
        raise ValueError("the scheduler must name every shard exactly once")
    files.extend([study,recipe,recipe.with_name(prefix+"-score.json")])
    run(prefix,labels,files,evaluate,review)
