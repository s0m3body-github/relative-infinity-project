"""Check both endpoints against every observational class at resolution 1/32."""
from itertools import product
from math import comb
from .batch import submit, tests
from .tag import TYPES, answers, census, paired, refreshed

PARTS = [str(i) for i in range(32)]


def evaluate(k):
    if k == "tests":
        return tests("foundations.agency.through.test_tag")
    return dict(flags=[], census=census(32,int(k),len(PARTS)))


def review(rows):
    counts = {key:sum(rows[k]["census"][key] for k in PARTS)
              for key in rows["0"]["census"]}
    flags = []
    if counts["mixtures"] != comb(37,5) or counts["flat"] != 1:
        flags.append("incomplete")
    programs = [answers(f,g) for f,g in product(range(4),repeat=2)]
    changes = []
    for z,z2,j in product(programs,programs,(0,1)):
        error = paired(z,z2,j)-paired(z,z,j)
        if abs(error) > (z != z2):
            flags.append("drift bound")
        changes.append(error)
    endpoints = [min(changes), max(changes)]
    if endpoints != [-1,1] or refreshed(TYPES[:2]) != refreshed(TYPES[4:]):
        flags.append("refresh")
    # An unauthorized copy of both controls at A can synthesize XOR locally.
    bypass = tuple((-1)**(x ^ j) for x,j in product((0,1),repeat=2))
    if bypass != answers(2,2):
        flags.append("illegal bypass")
    return dict(flags=flags, tests=rows["tests"]["tests"], census=counts,
                multiplicities=[programs.count(z) for z in TYPES], comparisons=len(changes),
                drift=endpoints, bypass=bypass)


if __name__ == "__main__":
    submit("throughtag", PARTS, ["tag-plan.md","tag.py","test_tag.py"], evaluate, review)
