"""Exact offset sweep on the decimal observations. No re-integration."""
from collections import defaultdict
from fractions import Fraction as F

HALF = F(1, 2)


def sign(x):
    return int(x > 0) - int(x < 0)


def measure(p, c=0, slope=0):
    a, b, d = p
    return round(a+c+slope) - 2*round(b+c) + round(d+c-slope)


def affine(p):
    """Return one exact (zero, slope) for each possible integer vote."""
    a, b, d = p
    raw = a - 2*b + d
    centre = round(raw)
    result = {}
    for m in range(centre-2, centre+3):
        e = F(raw-m)/4
        if abs(e) > HALF or (abs(e) == HALF and m % 2):
            continue
        # The target rounded triple is (m,0,0), errors (e,-e,e).
        c = -e-b
        slope = m+e-a-c
        c, slope = ((t+1) % 2 - 1 for t in (c, slope))
        if measure(p, c, slope) != m:
            raise ArithmeticError("invalid affine witness")
        result[m] = c, slope
    return result


def sweep(groups):
    """Scores include ties, lengths do not. Rows alternate positive and negative."""
    n = len(groups[0])
    if not n or any(len(group) != n for group in groups):
        raise ValueError("unmatched groups")
    rows = [p for group in groups for p in group]
    events = defaultdict(set)
    for i, p in enumerate(rows):
        for x in p:
            a = (HALF-x) % 1
            events[a].add(i)
            events[a+1].add(i)
    points = sorted({F(0), HALF, *events})
    end = F(2)
    counts = [[0, 0, 0] for group in groups]
    states = []

    def observation(i, c):
        return sign(measure(rows[i], c)) * (-1 if (i % n) % 2 else 1)

    # Start to the left of the wrap. Only incident triples can change.
    for i in range(len(rows)):
        v = observation(i, (points[-1]+end)/2)
        states.append(v)
        counts[i//n][1-v] += 1

    perfect = safe = F(0)
    best = None
    optimum = None
    max_correct, min_correct = 0, len(rows)
    isolated, specials = [], {}
    ties = 0
    perfect_points = 0

    def update(i, v):
        row = counts[i//n]
        row[1-states[i]] -= 1
        states[i] = v
        row[1-v] += 1

    def report(left, right):
        nonlocal perfect, safe, best, optimum, min_correct, max_correct, perfect_points
        width = right-left
        total = list(map(sum, zip(*counts)))
        good, blank, wrong = total
        min_correct, max_correct = min(min_correct, good), max(max_correct, good)
        if width == 0 and left in (0, HALF):
            specials["zero" if not left else "half"] = total
        if wrong:
            return
        safe += width
        if not blank:
            perfect += width
            perfect_points += int(width == 0)
        rank = (min(a for a, _, _ in counts), -blank, width)
        if best is None or rank > best:
            best = rank
            common = [j for j in range(n) if min(states[j::n]) == 1]
            optimum = dict(worst_correct=rank[0], blanks=blank, common=len(common),
                           unresolved=[j for j in range(n) if j not in common],
                           cell=[str(left), str(right)], sample=str((left+right)/2),
                           scores=[s.copy() for s in counts])

    for left, right in zip(points, points[1:]+[end], strict=True):
        changes = []
        for i in sorted(events[left]):
            before, tie, after = states[i], observation(i, left), observation(i, (left+right)/2)
            if tie != before and tie != after:
                isolated.append([str(left), i, before, tie, after])
            ties += int(tie != before or tie != after)
            update(i, tie)
            changes.append((i, after))
        report(left, left)
        for i, after in changes:
            update(i, after)
        report(left, right)
    return dict(**specials, perfect=str(perfect/end), safe_fraction=str(safe/end),
                perfect_points=perfect_points, safe=optimum, min_correct=min_correct,
                max_correct=max_correct, points=len(points), incident_changes=ties,
                isolated=isolated)
