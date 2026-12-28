"""Exhaustive supports and independent constructive primal certificates."""
from fractions import Fraction as F
from itertools import combinations, islice
from math import comb

from . import faces as lab
from .batch import submit, tests

BLOCKS = [f"b{i}" for i in range(40)]
MIX = [f"m{i}" for i in range(17)]


def evaluate(k):
    if k == "tests":
        return tests(__package__+".test_faces")
    i = int(k[1:])
    if k[0] == "m":
        mixtures = {}
        for j in range(8*i, min(8*i+8, 129)):
            weights = lab.local_certificate(F(j, 128))
            mixtures[str(j)] = {str(r): str(x) for r, x in weights.items()}
        return dict(mixtures=mixtures, flags=[])
    supports = set()
    count = independent = 0
    for indices in islice(combinations(range(len(lab.POINTS)), 7), i, None, len(BLOCKS)):
        count += 1
        face = lab.supporting(indices)
        independent += face is not None
        if face:
            supports.add(face)
    return dict(count=count, independent=independent, faces=sorted(supports), flags=[])


def review(rows):
    flags = [k for k, r in rows.items() if r["flags"]]
    total = sum(rows[k]["count"] for k in BLOCKS)
    rank7 = sum(rows[k]["independent"] for k in BLOCKS)
    normals = sorted({tuple(n) for k in BLOCKS for n in rows[k]["faces"]})
    if total != comb(20, 7) or not normals:
        raise ValueError("incomplete supports")
    for n in normals:
        values = [lab.dot(lab.orbit(t), n) for t in lab.TABLES]
        if min(values) != 0 or max(values) <= 0:
            raise ValueError("invalid facet")
    limits = sorted({lab.primitive(lab.bound(n)) for n in normals if lab.bound(n)[4] < 0})
    counts, stronger, physical = {}, [], []
    for k in MIX:
        for j, weights in rows[k]["mixtures"].items():
            s = F(int(j), 128)
            d = F(weights.get(str(len(lab.POINTS)), "0"))
            moments = lab.point(s, d)
            for i, t in enumerate(moments):
                if sum(F(weights.get(str(v), "0"))*p[i] for v, p in enumerate(lab.POINTS)) != t:
                    raise ValueError("primal")
            if min(map(F, weights.values())) < 0:
                raise ValueError("negative weight")
            values = [lab.dot(n, moments) for n in normals]
            if min(values) < 0 or not any(value == 0 and n[6] < 3*n[7]
                                          for value, n in zip(values, normals)):
                flags.append("missing tight upper bound at "+j)
            cuts = [i for i, bound in enumerate(limits) if
                    lab.dot(bound, (1, s, s*s, s**3, d)) == 0]
            key = ",".join(map(str, cuts))
            counts[key] = counts.get(key, 0)+1
            if 2*d < 1+s**3 and d < (1-s)**3:
                stronger.append(j)
            if d < (1-s)**3:
                physical.append(j)
    return dict(flags=flags, tests=rows["tests"]["tests"], subsets=total, rank7=rank7,
                facets=len(normals), supports=normals, upper=limits, active=counts,
                certificates=sum(counts.values()), above=physical, stronger=stronger)


if __name__ == "__main__":
    submit("agency-facets", BLOCKS+MIX, ["faces.py", "test_faces.py"], evaluate, review)
