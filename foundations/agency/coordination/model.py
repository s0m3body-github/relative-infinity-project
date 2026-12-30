"""All inputs matter here if changing any one alone changes this output."""
from collections import Counter
from fractions import Fraction as F
from itertools import product
import json
from ..through.relay import cut

MODES = ("live", "old_action", "old_goal", "preview", "swapped_load")
PARTS = ("short", "long", "two", "three", "four", "replay", "matched")


def loop(d, mode, replace, change="both"):
    """G and A have independent switches. Their old values can remain at bypasses."""
    if mode not in MODES or change not in ("goal", "action", "both"):
        raise ValueError((mode, change))
    histogram = [0]*8
    success = 0
    for old_g, old_a, fresh_g, fresh_a, noise in product(range(2), range(2), range(2),
                                                        range(2), range(8)):
        g = fresh_g if replace and change != "action" else old_g
        a = fresh_a if replace and change != "goal" else old_a
        retained = old_g if mode == "old_goal" else g
        outbound = old_a if mode in ("old_action", "preview") else a
        if mode == "preview":
            # A second wire carries the switch difference to the home operation.
            retained ^= a ^ old_a
        gate = 0b1001 if noise == 0 else 0b0110
        record = cut.run(retained, outbound, 0b10, gate, d)
        if any(record[:-1]):
            raise ValueError("answer before arrival")
        lamp = record[-1]
        delivered = lamp ^ (mode == "swapped_load")
        histogram[4*g+2*a+lamp] += 1
        success += (delivered ^ a == g)
    total = sum(histogram)
    fair = all(histogram[x]+histogram[x ^ j] == total//4
               for j in (1, 2, 4) for x in range(8))
    return dict(counts=histogram, fair_pairs=fair, correct=str(F(success, total)),
                time=2*d+1)


def star(n, x):
    return [x]+[x ^ (1 << j) for j in range(n)]


def sensitive(n, errors):
    # The target parity changes on each edge. Hence the error bit must stay put.
    return sum(len({errors[y] for y in star(n, x)}) == 1 for x in range(1 << n))


def census(n):
    """Integer lower convex envelope. Independently count output changes edge by edge."""
    size = 1 << n
    parity = [x.bit_count() & 1 for x in range(size)]
    best = {}
    mismatches = 0
    for y in product((0, 1), repeat=size):
        k = size-2*sum(a ^ b for a, b in zip(parity, y))
        d = sum(all(y[x] != y[x ^ (1 << j)] for j in range(n)) for x in range(size))
        best[k] = min(d, best.get(k, size))
        bound = max(0, size-(n+1)*((size-abs(k))//2))
        if n == 2:
            bound = max(bound, abs(k)//2)
        mismatches += d < bound
    hull = []
    for x, y in sorted(best.items()):
        while len(hull) >= 2:
            (a, b), (c, e) = hull[-2:]
            if (e-b)*(x-c) < (y-e)*(c-a):
                break
            hull.pop()
        hull.append((x, y))
    return dict(tables=1 << size, mismatches=mismatches,
                min_counts=[best[k] for k in sorted(best)],
                lower=[[str(F(x, size)), str(F(y, size))] for x, y in hull])


def matched(n):
    size = 1 << n
    # In each translated failure set, one of four disjoint classes is wrong.
    groups = [(x,) if n == 2 else (x, x ^ 7) for x in range(4)]
    def summarize(failures):
        counts = [0]*size
        d = 0
        for wrong in failures:
            err = [int(x in wrong) for x in range(size)]
            for x in range(size):
                counts[x] += (x.bit_count() & 1) ^ err[x]
            d += sensitive(n, err)
        return dict(response_counts=counts, full=str(F(d, size*len(failures))),
                    success=str(1-F(sum(map(len, failures)), size*len(failures))))
    return [summarize(groups), summarize([(), (), (), range(size)])]


def replay(n):
    """Even versus odd errors on a hidden subset. All other errors are independent."""
    depth = n+n%2
    subset = star(n, 0)[:depth]
    sides = [[], []]
    for v in product((0, 1), repeat=depth):
        sides[sum(v) % 2].append(v)
    errors = 0
    for i in range(depth):
        margins = [Counter(v[:i]+v[i+1:] for v in side) for side in sides]
        errors += margins[0] != margins[1]
    # Integrate out every unconstrained entry separately for each input.
    def expectation(side):
        total = F()
        for x in range(1 << n):
            sites = set(star(n, x))
            overlap = [j for j, site in enumerate(subset) if site in sites]
            free = len(sites)-len(overlap)
            for v in side:
                total += F(sum(all(v[j] == b for j in overlap) for b in (0, 1)), 1 << free)
        return total/(len(side)*(1 << n))
    even, odd = map(expectation, sides)
    # Check the observable polynomial for every pattern in the neighbourhood.
    terms = [s for s in range(1 << (n+1)) if s.bit_count() % 2 == 0]
    for bits in range(1 << (n+1)):
        estimate = sum((-1)**((bits & s).bit_count()) for s in terms)
        if estimate != (1 << n)*int(bits in (0, (1 << (n+1))-1)):
            errors += 1
    return dict(inputs=n, probes=max(s.bit_count() for s in terms),
                gap=str(even-odd), even=str(even), odd=str(odd), margin_errors=errors)


def probe(key):
    if key in ("short", "long"):
        d = 4 if key == "short" else 10
        return {arm: {mode: loop(d, mode, arm != "ordinary",
                                "both" if arm == "ordinary" else arm) for mode in MODES}
                for arm in ("ordinary", "goal", "action", "both")}
    if key == "matched":
        return {str(n): matched(n) for n in (2, 3)}
    if key == "replay":
        return [replay(n) for n in range(1, 9)]
    return census({"two": 2, "three": 3, "four": 4}[key])


if __name__ == "__main__":
    print(json.dumps({k: probe(k) for k in PARTS}, indent=2))
