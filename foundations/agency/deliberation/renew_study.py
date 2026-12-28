"""What can be preserved while later actions remain open to changes?"""
from .batch import submit, tests
from . import renew

PROGRAMS = [f"p{i}" for i in range(32)]
MIX = [f"m{i}" for i in range(17)]
MASKS = [f"h{i}" for i in [*range(1, 13), 16, 32, 64, 128, 256]]
OTHER = ["proof", "strategies"]


def evaluate(k):
    if k == "tests":
        return tests(__package__+".test_renew")
    if k in OTHER:
        return getattr(renew, k)()
    i = int(k[1:])
    if k[0] == "p":
        return renew.private(range(i*8, i*8+8))
    return renew.mixture(i) if k[0] == "m" else renew.masks(i)


def review(rows):
    flags = [k for k, r in rows.items() if r["flags"]]
    total = {field: sum(rows[k][field] for k in PROGRAMS)
             for field in ("programs", "outside", "equality", "renewed")}
    targets = sum(rows[k]["targets"] for k in MIX)
    if total["programs"] != 256**3 or targets != 129 or not total["renewed"]:
        flags.append("incomplete")
    return dict(flags=flags, tests=rows["tests"]["tests"], counts=total,
                highest_numerator=max(rows[k]["max_mean_numerator"] for k in PROGRAMS),
                mixtures=targets, proof=rows["proof"]["polynomials"],
                extreme=rows["strategies"], longest=rows[MASKS[-1]])


if __name__ == "__main__":
    submit("agency-renew", PROGRAMS+MIX+MASKS+OTHER,
           ["renewal-plan.md", "learner.py", "veto.py", "faces.py", "facets.json",
            "renew.py", "test_renew.py"], evaluate, review)
