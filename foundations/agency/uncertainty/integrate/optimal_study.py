"""Certify the attainable joint decision bound by integer signs on both sides."""
from . import cut_study as parent, optimal as lab
from synthesis.consolidation.world.relational.reflector.batch import run, tests
import json
D = parent.D
NAME = "agency-certifycuts"
FILES = [*parent.FILES,parent.__file__,D/"optimal.py",D/"test_optimal.py",D/"cut.patch",D/"cut-first.json",
         f"rip_queue/studies/{NAME}.json",
         *(f"rip_queue/recipes/{NAME}-{a}.json" for a in ("run","score"))]
PARTS = ["tests",*(f"n{i}" for i in range(1,17))]


def evaluate(part):
    if part=="tests":
        return tests(__package__+".test_cut",__package__+".test_optimal")
    return lab.proof(int(part[1:]))


def review(rows):
    prior = json.loads((D/"cut-first.json").read_bytes())
    assert set(prior["flags"])=={"tests","review"}
    first = {**prior["results"],"tests":rows["tests"]}
    flags = parent.review(first)["flags"]
    verified = []
    for n in range(1,17):
        part = f"n{n}"
        if rows[part]["flags"]:
            flags.append(part)
        else:
            assert first[part]["short"]==rows[part]["attainable"]
            verified.append(n)
    return dict(flags=flags,tests=rows["tests"]["tests"],certified=verified,
                witnesses=lab.witness(),common=first["r4"])


if __name__=="__main__":
    run(NAME,PARTS,FILES,evaluate,review)
