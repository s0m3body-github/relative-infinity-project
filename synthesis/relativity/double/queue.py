"""Launch through the shared client, journal exact IDs, or replay downloaded reductions."""

import json
from pathlib import Path
import subprocess
import sys
import re
from rip_queue.data import atomic

HERE = Path(__file__).resolve().parent
BUILD = HERE.parents[2] / "build/double-parity"
NAMES = ("double-orbit", "double-transfer")
JOURNAL = BUILD / "studies.json"


def client(*args):
    return json.loads(
        subprocess.check_output([sys.executable, "-S", "-m", "rip_queue.client", *args])
    )


def record(detail, name, rev):
    if (
        detail["revision"] != rev
        or detail["study"] != name
        or detail["total"] != 109
        or [s["name"] for s in detail["stages"]] != ["stars", "evaluation"]
        or [len(s["jobs"]) for s in detail["stages"]] != [108, 1]
    ):
        raise ValueError("unexpected study graph")
    return dict(
        id=detail["id"],
        revision=rev,
        jobs=detail["total"],
        evaluation=detail["stages"][-1]["jobs"][0]["id"],
    )


def launch(rev):
    if not re.fullmatch("[a-f0-9]{40}", rev):
        raise ValueError("provide a full commit")
    BUILD.mkdir(parents=True, exist_ok=True)
    metadata = client("studies", "--json")
    if not set(NAMES) <= set(t["name"] for t in metadata["templates"]):
        raise ValueError("pinned recipes absent from the shared catalogue")
    journal = json.loads(JOURNAL.read_bytes()) if JOURNAL.exists() else {}
    if any(v["revision"] != rev for v in journal.values()):
        raise ValueError("retain previous receipts before changing revision")
    for name in NAMES:
        sid = client("start", name, "--revision", rev)["id"]
        result = record(client("studies", sid, "--json"), name, rev)
        if result["id"] != sid or result != journal.get(name, result):
            raise ValueError("study ID changed")
        journal[name] = result
        atomic(JOURNAL, (json.dumps(journal, indent=2, sort_keys=True) + "\n").encode())
        print(name, result, flush=True)


def collect():
    from . import study, transfer
    from ..motion.verify import verify
    from ..parity.verify import same

    specs = json.loads(JOURNAL.read_bytes())
    for name, mod, filename in zip(
        NAMES, (study, transfer), ("local-orbit", "local-transfer-32768")
    ):
        result = verify(
            name,
            True,
            specs=specs,
            source=BUILD / "digests.json",
            reducers={name: mod.reduce},
            output=BUILD,
        )
        returned = json.loads((BUILD / (name + "-result.json")).read_bytes())
        returned.pop("inputs")
        same(returned, json.loads((BUILD / (filename + ".json")).read_bytes()))
        print(name, result, flush=True)


if __name__ == "__main__":
    if sys.argv[1:] == ["collect"]:
        collect()
    elif len(sys.argv) == 3 and sys.argv[1] == "launch":
        launch(sys.argv[2])
    else:
        raise SystemExit("use launch COMMIT or collect")
