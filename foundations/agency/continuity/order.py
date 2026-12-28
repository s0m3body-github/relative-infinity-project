"""Certify a memory limit by the common optimal final actions of each history."""
from fractions import Fraction as F
from itertools import combinations

from .inherit import incoming, CODES
from .frontier import programs


def regions(index,m):
    """Group physically issued programs by the affine task mass of this record."""
    table = {}
    start,stop = [incoming(F(z))[divmod(index,4)][2:] for z in (0,1)]
    for j,(a,b) in enumerate(programs(m)):
        u,v = (int(a*x+b*y) for x,y in (start,stop))
        table.setdefault((u,v-u),[]).append(j)
    return [[u,v,ids] for (u,v),ids in sorted(table.items())]


def options(row,z):
    # Positive denominators preserve the comparison even at a tie.
    top = max(x*z.denominator+y*z.numerator for x,y,_ in row)
    return {i for x,y,seq in row if x*z.denominator+y*z.numerator==top for i in seq}


def knots(row):
    boundaries = set()
    for (a,b,_),(x,y,_) in combinations(row,2):
        if y!=b:
            z = F(a-x,y-b)
            if 0<z<1 and all(a+b*z>=u+v*z for u,v,_ in row):
                boundaries.add(z)
    return boundaries


def costs(rows,z):
    def valid(a):
        choices = [options(row,z) for row in rows[4*a:4*a+4]]
        return {code for code in CODES if all(set.intersection(
            *(s for s,i in zip(choices,code) if i==symbol)) for symbol in set(code))}

    def size(codes):
        return 1+min(max(c) for c in codes)

    left,right = valid(0),valid(1)
    return str(z),size(left&right),[size(left),size(right)]


def certificate(rows):
    roots = {F(0), F(1)}
    for row in rows:
        roots.update(knots(row))
    boundaries = sorted(roots)
    sites = roots | {(a+b)/2 for a,b in zip(boundaries,boundaries[1:])}
    points = [costs(rows,z) for z in sorted(sites)]
    flags = []
    for x,pre,post in points:
        expected = 3 if F(119,121)*abs(1-2*F(x))>=F(47,63) else 4
        if pre!=4 or post!=[expected,expected]:
            flags.append(x)
    if not {F(905,7497),1-F(905,7497)}<=roots:
        flags.append("missing boundary")
    return dict(flags=flags,knots=list(map(str,boundaries)),regions=points)
