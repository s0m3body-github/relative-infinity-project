"""Cross the two separately calibrated changes without a teaching trial."""
from statistics import mean
from .batch import submit, tests
from .reserves import SIZES, REPEATS, transfer

PARTS = [f"r{i}" for i in range(len(SIZES)*REPEATS)]


def evaluate(k):
    if k == "tests":
        return tests(__package__+".test_reserves")
    i = int(k[1:])
    return transfer(SIZES[i//REPEATS],i)


def group(samples):
    return dict(first=sum(r["held"] for r in samples),
                complete=sum(r["counts"]["cross"]==4 for r in samples),
                counts={field:sum(r["counts"][field] for r in samples)
                        for field in samples[0]["counts"]},
                live=mean(x for r in samples for x in r["live"]),
                disconnected=mean(x for r in samples for x in r["donor"]),
                cells=sum(r["cells"] for r in samples),
                silence=sum(r["silence"] for r in samples))


def review(rows):
    groups = {str(n):group([rows[k] for k in PARTS if rows[k]["n"] == n]) for n in SIZES}
    flags = [k for k,r in rows.items() if r["flags"]]
    large = groups[str(SIZES[-1])]
    if (large["first"] <= REPEATS/2 or large["complete"] <= REPEATS/2 or
            large["counts"]["paid"] <= large["counts"]["disconnected"]):
        flags.append("transfer")
    return dict(flags=flags, tests=rows["tests"]["tests"],groups=groups)


if __name__ == "__main__":
    submit("agency-reserves",PARTS,["reserves.py","test_reserves.py","reserve-plan.md"],
           evaluate,review)
