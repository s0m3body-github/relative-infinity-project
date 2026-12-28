"""Check both sides of the change in cheapest coordinated response."""
from .batch import submit, tests
from .dependence import trial

PARTS = [f"d{i}" for i in range(40)]


def evaluate(k):
    if k == "tests":
        return tests(__package__+".test_dependence")
    i,j = divmod(int(k[1:]),8)
    return trial(i/4,j)


def review(rows):
    results = [rows[k] for k in PARTS]
    return dict(flags=[k for k,r in rows.items() if r["flags"]], tests=rows["tests"]["tests"],
                pairs=sum(r["pairs"] for r in results), dense=sum(r["dense"] for r in results),
                residual=max(r["residual"] for r in results), least=min(r["least"] for r in results),
                limits=[[r["v"],r["examples"][-1]] for r in results if not r["shard"]])


if __name__ == "__main__":
    submit("agency-tapecost",PARTS,
           ["dependence.py","test_dependence.py","dependence-plan.md"],evaluate,review)
