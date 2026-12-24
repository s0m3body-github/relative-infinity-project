"""Verify downloaded studies against the launch inventory. No jobs are submitted."""

import hashlib
import json
from pathlib import Path
import sys
from rip_queue.parallel_reductions import verified_steps
from rip_queue.verify_composition import compare, BASE
from . import repair

RUNS = json.loads(Path(__file__).with_name("studies.json").read_text())
REPAIR_SHA = "d9448704b068c599c413e0a81afb1aa6ef859ecd5a85268bc05b884de229918b"


def verify(name):
    study = RUNS[name]
    seen = {}

    def read(i, h=None):
        raw = (BASE / (i + ".json")).read_bytes()
        digest = hashlib.sha256(raw).hexdigest()
        if h and digest != h:
            raise ValueError("Digest mismatch " + i)
        obj = json.loads(raw)
        r = obj["run"]
        if (
            r["id"] != i
            or r["revision"] != study["revision"]
            or r["status"] != "completed"
            or not verified_steps(r, obj["receipts"])
        ):
            raise ValueError("Wrong revision or incomplete " + i)
        f = {k: v["data"] for k, v in obj["files"].items()}
        if len(f) != 1:
            raise ValueError("Wrong file count")
        out = next(iter(f.values()))
        links = out.get("inputs", {})
        if set(r.get("after", [])) != set(links):
            raise ValueError("Broken parent links")
        seen[i] = digest
        return r["parameters"], f, links

    todo = {}
    roots = {}
    for i in study["final"]:
        _, files, links = read(i, REPAIR_SHA if name == "s2-precision" else None)
        roots[i] = seen[i]
        if name == "s2-precision":
            packets = [read(k, h)[:2] for k, h in links.items()]
            compare(
                repair.assess(packets),
                {k: v for k, v in files["repair.json"].items() if k != "inputs"},
                relative=1e-12,
            )
        for k, h in links.items():
            if todo.setdefault(k, h) != h:
                raise ValueError("Conflicting inputs")
    while todo:
        i, h = todo.popitem()
        if i in seen:
            if seen[i] != h:
                raise ValueError("Changed shared evidence")
            continue
        _, _, links = read(i, h)
        for k, v in links.items():
            if todo.setdefault(k, v) != v:
                raise ValueError("Conflicting inputs")
    if len(seen) != study["total"]:
        raise ValueError("Missing or repeated runs")
    return dict(name=name, verified=len(seen), roots=roots)


if __name__ == "__main__":
    for key in sys.argv[1:] or RUNS:
        print(json.dumps(verify(key)))
