"""Submit the named evidence and preserve source digests for every trial."""
from pathlib import Path
from synthesis.consolidation.world.relational.reflector.batch import run, tests


def submit(name, parts, inputs, evaluate, review):
    here = Path(__file__).parent
    queue = Path("rip_queue")
    files = [here/p for p in ("__init__.py", "protocol.md", "batch.py", *inputs)]
    files.append(queue/"studies"/f"agency-{name}.json")
    files.extend(queue/"recipes"/f"agency-{name}-{kind}.json" for kind in ("run", "score"))
    run("agency-"+name, ["tests", *parts], files, evaluate, review)


def plain(obj):
    if isinstance(obj, dict):
        return {str(k):plain(v) for k,v in obj.items()}
    if isinstance(obj, (tuple,list)):
        return [plain(v) for v in obj]
    return obj if obj is None or isinstance(obj,(str,int)) else str(obj)


BODY = ["bodies.py", "../surprise/carry.py", "../surprise/demand.py",
        "../lifetime/cell.py", "../lifetime/mark.py", "../lifetime/forward.py"]
