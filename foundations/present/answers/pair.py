"""A common-hidden-state comparison, with the later wing free to use both inputs."""

from collections import Counter
from itertools import product

INPUTS = tuple(product(range(2), repeat=2))


def table(fault, coin):
    """Two deterministic local response maps with a single lost CHSH context."""
    u0 = coin
    b0 = u0 ^ (fault == (0, 0))
    b1 = u0 ^ (fault == (0, 1))
    u1 = b0 ^ (fault == (1, 0))
    return (u0, u1), (b0, b1)


def replay(u, b, i, y):
    """A first, then B first. Only the later answer is repaired."""
    return (u[i], u[i] ^ (i * y)), (b[y] ^ (i * y), b[y])


def exhaustive(first):
    counts = Counter()
    for tail in product(range(2), repeat=8):
        changed = left = right = 0
        for k, (i, y) in enumerate(INPUTS):
            ab = (first[i], tail[k])
            ba = (tail[4 + k], first[2 + y])
            changed += ab != ba
            left += ab[0] ^ ab[1] == i * y
            right += ba[0] ^ ba[1] == i * y
        if max(left, right) > 3 + int(changed > 0) or max(left, right) > 3 + changed:
            raise ArithmeticError("local limit")
        counts[changed, left, right] += 1
    return counts


def summarize(counts):
    """Keep the perfect score distinct from how often an answer changed."""
    perfect = {
        str(k): n
        for (k, left, right), n in sorted(counts.items())
        if left == right == len(INPUTS) and n
    }
    return dict(
        programs=sum(counts.values()),
        insensitive=sum(n for (k, _, _), n in counts.items() if k == 0),
        perfectBoth=sum(perfect.values()),
        perfectByChangedSettings=perfect,
    )
