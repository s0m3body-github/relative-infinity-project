"""Portable replay of the archived evidence. Run at the repository root."""
import json
from pathlib import Path
import sys

from rip_queue.data import sha
from . import audit, count


def replay():
    reports = {}
    files = [Path(__file__)]
    for name, runner in (("exchange", audit), ("count", count)):
        source = count.HERE/(name+"-results.json")
        files.append(source)
        stored = json.loads(source.read_bytes())
        if set(runner.PARTS) != stored["results"].keys() or stored["flags"]:
            raise ValueError(f"{name} incomplete or flagged")
        changed = []
        for part in runner.PARTS:
            row = runner.evaluate(part)
            # Convert tuples and normalize JSON object keys as in the workers.
            if json.loads(json.dumps(row, allow_nan=False)) != stored["results"][part]:
                changed.append(part)
        reports[name] = dict(parts=list(runner.PARTS), changed=changed,
                             tests=stored["results"]["tests"]["tests"])
    # The original count report names two source paths in the worker mount.
    # Require relative lookup so the same command works outside the scheduler.
    old = stored["sources"]
    delta = {key:dict(previous=old.get(key), current=count.SOURCES.get(key))
             for key in old.keys() | count.SOURCES.keys() if old.get(key) != count.SOURCES.get(key)}
    if set(delta) != {"synthesis/consolidation/world/relational/count.py"}:
        raise ValueError("unexpected source changes since the original count comparison")
    return dict(reports=reports, source_change=delta,
                sources={str(p.resolve().relative_to(Path.cwd())):sha(p) for p in files})


if __name__ == "__main__":
    result = replay()
    if sys.argv[1:] == ["--queue"]:
        from rip_queue.science import evidence, verdict
        evidence("replay", result)
        verdict("diagnostic")
    else:
        print(json.dumps(result, indent=2))
    if any(v["changed"] for v in result["reports"].values()):
        raise SystemExit("inspect changed records")
