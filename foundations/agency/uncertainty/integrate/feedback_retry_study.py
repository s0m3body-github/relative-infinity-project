"""Distinguish late long requests from late short readings at both hop speeds."""
from . import feedback_study as parent
from synthesis.consolidation.world.relational.reflector.batch import run, tests
import json
D = parent.D
NAME = "agency-requests"
FILES = [*parent.FILES,parent.__file__,D/"timing.patch",D/"policy-first.json",
         f"rip_queue/studies/{NAME}.json",
         *(f"rip_queue/recipes/{NAME}-{a}.json" for a in ("run","score"))]
PARTS = ["tests",*(f"b{i}" for i in range(16))]


def evaluate(part):
    return parent.evaluate(part)


def review(rows):
    old = json.loads((D/"policy-first.json").read_bytes())
    assert sorted(old["failed"])==["b0","b12","b2","b3","b8"]
    assert old["results"]["tests"]["flags"][0][0].endswith("test_return")
    assert set(parent.PARTS)==set(old["results"])|set(old["failed"])
    for k in set(rows)&set(old["results"])-{"tests"}:
        assert json.loads(json.dumps(rows[k]))==old["results"][k]
    report = parent.review({**old["results"],**rows})
    report["retained"] = sorted(set(old["results"])-set(rows))
    return report


if __name__=="__main__":
    run(NAME,PARTS,FILES,evaluate,review)
