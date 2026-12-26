"""Finite transit on a prepared graph. The endpoint record is one sign."""
from collections import Counter
from fractions import Fraction
from itertools import combinations, product
from math import sqrt


def arrival(routes, cut=False):
    """Shortest enabled route. The ordinary spatial path has three unit edges."""
    if any(type(n) is not int or n < 1 for n in routes):
        raise ValueError("A physical route needs a positive integer number of edges")
    return min((3, *(routes[1:] if cut else routes)))


def deliver(bit, routes, deadline, cut=False):
    """One hop per tick. No message means that the receiver must decide locally."""
    if type(deadline) is not int or deadline < 0:
        raise ValueError("Invalid deadline")
    if bit not in (0, 1):
        raise ValueError("Only a binary index can travel")
    # Each chain is prepared empty. Removing a route deletes its connections.
    arrival(routes, cut)  # validate all lengths even if one route is disabled
    channels = [[bit] + [None]*h for h in (3, *(routes[1:] if cut else routes))]
    for _ in range(deadline):
        channels = [[None, *wire[:-1]] for wire in channels]
        for wire in channels:
            if wire[-1] is not None:
                return wire[-1]  # the first arrival latches the index
    return None


def select(projections):
    return int(abs(projections[1]) > abs(projections[0]))


def read(projections, message=None):
    """Return only the sign. Ties in the local selector go to candidate zero."""
    i = select(projections) if message is None else message
    return -1 if projections[i] < 0 else 1


def pair(a, b, routes, deadline, cut=False):
    """A is the designated sender. Neither readout receives the remote setting."""
    i = select(a)
    return read(a, i), read(b, deliver(i, routes, deadline, cut))


def masked_pair(x, y, mask):
    """Adverse control. The transmitted bit here carries a setting."""
    message = deliver(x, (1,), 1)
    return mask, mask * (-1)**(message*y)


def three_body(x, y, z, a, b, coin):
    """Extra parity rule with two one-bit routes to C and three shared signs."""
    first = deliver(x, (1,), 1)
    second = deliver(y, (1,), 1)
    count = first+second+z
    parity = coin if count % 2 else (-1)**(count//2)
    return a, b, a*b*parity


def no_signalling(table):
    """Exact distributions for all proper coalitions over a full binary settings grid."""
    if not table:
        raise ValueError("Empty settings table")
    n = len(next(iter(table)))
    if n < 2 or set(table) != set(product((0, 1), repeat=n)):
        raise ValueError("Incomplete setting grid")
    for rows in table.values():
        if not rows or any(len(row) != n or not set(row) <= {-1, 1} for row in rows):
            raise ValueError("Incomplete signs")
    for size in range(1, n):
        for subset in combinations(range(n), size):
            seen = {}
            for settings, rows in table.items():
                key = tuple(settings[i] for i in subset)
                counts = Counter(tuple(row[i] for i in subset) for row in rows)
                dist = {out: Fraction(k, len(rows)) for out, k in counts.items()}
                if seen.setdefault(key, dist) != dist:
                    return False
    return True


def controls():
    signs = (-1, 1)
    pr = {(x, y): [masked_pair(x, y, m) for m in signs]
          for x, y in product((0, 1), repeat=2)}
    tri = {xyz: [three_body(*xyz, *m) for m in product(signs, repeat=3)]
           for xyz in product((0, 1), repeat=3)}
    chsh = sum((-1)**(x*y) * Fraction(sum(a*b for a, b in rows), len(rows))
               for (x, y), rows in pr.items())
    mermin = sum((1 if sum(xyz) == 0 else -1) *
                 Fraction(sum(a*b*c for a, b, c in rows), len(rows))
                 for xyz, rows in tri.items() if not sum(xyz) % 2)
    # The copied selector has a different signature. Integrate |cos(phi)|/4
    # over the two same-sign quadrants for the two orthogonal receivers.
    p_plus = 1/sqrt(2)
    p_minus = 1-p_plus
    return dict(masked=dict(chsh=float(chsh), no_signalling=no_signalling(pr)),
                three=dict(mermin=float(mermin), no_signalling=no_signalling(tri)),
                copy_bc_tv=p_plus-p_minus, copy_chsh_sum=4*sqrt(2))
