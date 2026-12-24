"""Verify the frozen attempts and replay each aggregate. Pass --fetch to collect missing packets."""

import argparse
from collections import Counter
import json
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import hashlib
from rip_queue.client import Client
from rip_queue.studies import expand
from ..parity import verify as old
from . import optics, orientation, radio, rotation, white

HERE = Path(__file__).parent
ROOT = HERE.parents[2]
BUILD = ROOT / "build/motion-parity"
SPECS = json.loads((HERE / "studies.json").read_text())
DIGESTS = HERE / "digests.json"
REPLAY = {
    "motion-spin": rotation.reduce,
    "motion-star": lambda p: dict(results=white.reduce(p)),
    "motion-radio": radio.reduce,
    "motion-orientation": orientation.reduce,
    "motion-fit": lambda p: optics.combine(p, False),
    "motion-draw": lambda p: optics.combine(p, True),
}


def verify(
    name, fetch=False, *, specs=SPECS, source=DIGESTS, reducers=REPLAY, output=BUILD
):
    spec = specs[name]
    job = spec["evaluation"]
    digests = json.loads(source.read_bytes()) if source.is_file() else {}

    def local(i):
        path = old.BASE / (i + ".json")
        if not path.is_file() and fetch:
            Client().fetch(i)
        return path

    if name not in digests and fetch:
        # First collection pins the evaluation attested by the API.
        digest = Client().fetch(job)["sha256"]
    else:
        digest = (
            digests.get(name) or hashlib.sha256(local(job).read_bytes()).hexdigest()
        )
    graph = json.loads((ROOT / "rip_queue/studies" / (name + ".json")).read_bytes())
    wanted = Counter(old.grid_key(recipe, p) for _, recipe, p, _ in expand(graph))
    have = Counter()
    hosts = Counter()

    def read(pair):
        i, h = pair
        local(i)
        return old.read(i, h, spec["revision"])

    def record(d):
        run, files, receipt = d
        have[old.grid_key(run["recipe"], run["parameters"])] += 1
        hosts[receipt.get("execution_host") or "brain"] += 1
        return run["parameters"], files

    root = record(read((job, digest)))[1]
    result = next(iter(root.values()))
    links = result["inputs"]
    if len(links) + 1 != spec["jobs"] or job in links:
        raise ValueError("attempt count")
    with ThreadPoolExecutor(max_workers=4) as pool:
        children = [record(d) for d in pool.map(read, sorted(links.items()))]
    if have != wanted:
        raise ValueError("grid mismatch")
    replay = reducers[name](children)
    old.same(
        json.loads(json.dumps(replay, allow_nan=False)),
        {k: v for k, v in result.items() if k != "inputs"},
    )
    output.mkdir(parents=True, exist_ok=True)
    (output / (name + "-result.json")).write_text(
        json.dumps(result, allow_nan=False) + "\n"
    )
    return dict(
        packets=sum(hosts.values()),
        hosts=dict(hosts),
        sha256=digest,
        pinned=name in digests,
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--fetch", action="store_true")
    parser.add_argument("names", nargs="*")
    args = parser.parse_args()
    for name in args.names or SPECS:
        print(name, verify(name, args.fetch), flush=True)


if __name__ == "__main__":
    main()
