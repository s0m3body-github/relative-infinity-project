"""Preserve original scores, with separate, initially unassessed mechanism links."""
from collections import Counter
import csv
import json
from pathlib import Path

from rip_queue.data import sha
from rip_queue.parallel_reductions import parents
from rip_queue.science import evidence, verdict

HERE = Path(__file__).parent
PREPS = ("ideal", "stage-survival")
BASE = Path("cosmology/emergent/observability/sequence_regression.json")
TABLE = Path("simulator/measurement-results.csv")
INVENTORY = HERE/"inventory.json"


def register(packets):
    rows = {tuple(sorted(p.items())): files for p, files in packets}
    if len(rows) != 5:
        raise ValueError("need discovery, both measurement and parity replays")
    tests = rows[()]["simulator-tests.json"]
    flags = []
    if not tests["tests"] or any(tests[k] for k in tests if k != "tests"):
        flags.append("tests")
    baseline = json.loads(BASE.read_bytes())["results"]
    inventory = json.loads(INVENTORY.read_bytes())
    with TABLE.open() as stream:
        table = list(csv.DictReader(stream))
    cases, scores = {}, {}
    for prep in PREPS:
        current = rows[(("case", "all"), ("preparation", prep))]["measurements.json"]
        audit = rows[(("preparation", prep),)]["parity.json"]
        old = {z["case"]: [z["hajduch_verdict"], z["reference_verdict"]]
               for z in table if z["preparation"] == prep}
        fresh = {z["case"]: [z["candidate"], z["reference"]] for z in current["readings"]}
        if not (current["cases"] == len(fresh) == len(old) == audit["cases"] == 261
                and old.keys() == fresh.keys() and prep == current["preparation"] == audit["preparation"]):
            raise ValueError("register changed size or identity")
        changed = {k: [old[k], fresh[k]] for k in old if old[k] != fresh[k]}
        if changed or audit != baseline[prep]["parity"] or current["scores"] != baseline[prep]["counts"]:
            flags.append(prep)
        scores[prep] = dict(changed=changed, parity=audit, counts=current["scores"],
                            observations=current["observations"], reports=current["report_sha256"])
        for case, outcomes in fresh.items():
            entry = cases.setdefault(case, dict(mechanism=case if case in inventory["uses"] else None))
            entry[prep] = outcomes
    if len(cases) != 261:
        raise ValueError("case identities differ by preparation")
    costs = {}
    for use, groups in inventory["uses"].items():
        ids = [k for k, v in inventory["dependencies"].items() if v[1] in groups]
        costs[use] = dict(ids=ids, by_category=dict(Counter(inventory["dependencies"][k][0] for k in ids)))
    return dict(tests=tests, scores=scores, cases=cases, inventory=costs, flags=flags,
                order=["candidate", "reference"], unassessed=sum(z["mechanism"] is None for z in cases.values()),
                sources={str(p): sha(p) for p in (TABLE, INVENTORY, BASE, Path(__file__),
                                                   Path("simulator/world.py"), Path("simulator/relational.py"))})


if __name__ == "__main__":
    packets, inputs = parents(("simulator-tests", "measurement-replay", "parity-register"))
    result = register(packets)
    evidence("summary", dict(inputs=inputs, **result))
    verdict("diagnostic")
