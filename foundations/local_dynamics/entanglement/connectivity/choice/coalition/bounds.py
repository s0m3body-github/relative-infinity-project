"""Construct and check a joint distribution without a microscopic model."""
from itertools import product
from math import fsum, isfinite

BITS = tuple(product((0, 1), repeat=3))
SIGNS = tuple(product((-1, 1), repeat=3))


def construct(b, c):
    if not (0 <= b <= 1 and 0 <= c <= 1):
        raise ValueError("Invalid pair contrast")
    m = max(0., b+c-1)
    table = {}
    for x, y, z in BITS:
        r, s = (-1)**(x*y), (-1)**(x*z)
        table[x,y,z] = {(i,j,k): (1+i*j*r*b+i*k*s*c+j*k*r*s*m)/8 for i,j,k in SIGNS}
    return table


def verify(table, b, c, zero_triple=False, tol=1e-8):
    """Check all outcome pairs directly, including independence of the unused setting."""
    if table.keys() != set(BITS):
        raise ValueError("Missing or extra setting")
    for (x,y,z), row in table.items():
        if (row.keys() != set(SIGNS) or any(not isfinite(p) or p < -tol for p in row.values())
                or abs(fsum(row.values())-1) > tol):
            raise ValueError("Invalid probability distribution")
        for a, receiver in product((-1, 1), repeat=2):
            for index, setting, contrast in ((1,y,b), (2,z,c)):
                actual = fsum(p for event, p in row.items()
                              if event[0] == a and event[index] == receiver)
                expected = (1 + a*receiver*contrast*(-1)**(x*setting))/4
                if abs(actual-expected) > tol:
                    raise ValueError("Wrong pair law")
        if zero_triple and abs(fsum(i*j*k*p for (i,j,k),p in row.items())) > tol:
            raise ValueError("Nonzero triple moment")
    return max(.5*fsum(abs(fsum(table[0,y,z][i,j,k]-table[1,y,z][i,j,k] for i in (-1, 1)))
                        for j,k in product((-1, 1), repeat=2))
               for y,z in product((0, 1), repeat=2))
