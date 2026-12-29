"""Exhaustive exact grouping checks for simultaneous binary records."""
from collections import Counter
from fractions import Fraction as F
from itertools import permutations
from math import factorial, lcm, prod


def paths(width):
    for order in permutations(range(width)):
        seen, steps = 0, []
        for i in order:
            steps.append((seen, i))
            seen |= 1 << i
        yield steps


FOUR = list(paths(4))


def branch_sizes(words, seen, i):
    counts = {}
    for w in words:
        counts.setdefault(w & seen, [0,0])[(w >> i) & 1] += 1
    return counts.values()


def compare(words):
    """Min, max ordinary chain and joint collision score. Repetition gives mass."""
    n = len(words)
    scale = lcm(*range(1,n+1))
    # For entropy use integer ratios raised to the total mass n.
    entropy = n**n
    counts = Counter(words)
    normalizer = prod(c**c for c in counts.values())
    unequal = n*n - sum(c*c for c in counts.values())
    edges = {}
    totals = []
    for path in FOUR:
        a = b = 1
        total = count = 0
        for edge in path:
            if edge not in edges:
                x = y = 1
                mismatches = variance = 0
                for l,r in branch_sizes(words,*edge):
                    x *= (l+r)**(l+r)
                    y *= l**l * r**r
                    mismatches += 2*l*r
                    variance += 4*l*r*(scale//(l+r))
                edges[edge] = x,y,mismatches,variance
            x,y,mismatches,variance = edges[edge]
            a *= x
            b *= y
            count += mismatches
            total += variance
        if a*normalizer != b*entropy or count != unequal:
            raise ArithmeticError("order changed a joint total")
        totals.append(total)
    return F(min(totals),n*scale), F(max(totals),n*scale), F(2*unequal,n*n)


def shares(words,width):
    """Average entropy increments for the fair-or-determined controls."""
    totals = [0]*width
    for path in paths(width):
        for seen,i in path:
            for l,r in branch_sizes(words,seen,i):
                if l and r:
                    if l!=r:
                        raise ValueError("this control requires fair branches")
                    totals[i] += l+r
    return [F(t,len(words)*factorial(width)) for t in totals]
