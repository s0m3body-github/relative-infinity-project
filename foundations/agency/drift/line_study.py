"""Check eight delays and all records under both initial and final sign ambiguity."""
from itertools import product
from .batch import plain, submit, tests
from .pairs import verify

PARTS = ["".join(map(str,p)) for p in product((4,7,8),(0,4,7,8),(6,8),(7,8))]


def evaluate(k):
    if k=="tests":
        return tests("foundations.agency.drift.test_channel","foundations.agency.actuator.test_line")
    return plain(verify(*map(int,k)))


def review(rows):
    return dict(flags=[],tests=rows["tests"]["tests"],swaps=len(PARTS),
                input_separates=sum(rows[k]["separated"] for k in PARTS),
                lag_comparisons=sum(2*len(rows[k]["lag"]) for k in PARTS))


if __name__=="__main__":
    submit("driftline",PARTS,["pairs.py","test_channel.py","../actuator/test_line.py"],
           evaluate,review)
