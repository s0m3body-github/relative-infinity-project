"""Replay each reduction, locally for readers or within a pinned study."""
from hashlib import sha256
from importlib import import_module
import json
import os
from pathlib import Path
import sys

from ..reproduce import equal

HERE = Path(__file__).parent
MODELS = ("cut", "word", "meter", "switch")


def normalized(row):
    return json.loads(json.dumps(row, allow_nan=False))


def replay(name):
    if name not in (*MODELS, "opto", "verify"):
        raise ValueError(name)
    summary = json.loads((HERE / f"relay{name}.json").read_text())
    for file, digest in summary["sources"].items():
        if sha256(Path(file).read_bytes()).hexdigest() != digest:
            raise ValueError("changed input " + file)
    driver = import_module("."+name+"_study", __package__)
    rows = {k: driver.evaluate(k) for k in ("tests", *driver.PARTS)}
    audit = driver.review(rows)
    flags = [k for k, row in rows.items() if row["flags"]]
    if audit["flags"] or summary["flags"]:
        flags.append("flags")
    for field, fresh in [("audit", audit), ("results", rows)]:
        if not equal(summary[field], normalized(fresh)):
            flags.append(field)
    return dict(flags=flags, tests=audit["tests"], arms=len(driver.PARTS),
                files=len(summary["sources"]))


if __name__ == "__main__":
    os.environ.setdefault("RIP_DATASETS", json.dumps({"agency-rebound": "."}))
    for key in sys.argv[1:] or MODELS:
        result = replay(key)
        print(key, result, flush=True)
        if result["flags"]:
            raise SystemExit(1)
