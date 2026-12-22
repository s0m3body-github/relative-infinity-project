"""Exact colour counts for recorded binary floating point readings. Standard library."""
from itertools import combinations


def check(condition, message):
    if not condition:
        raise ArithmeticError(message)


def controls():
    for n, expected in ((4, 2), (5, 3)):
        edges = [{(i-1) % n, (i+1) % n} for i in range(n)]
        result = solve(edges)
        check(result["count"] == expected and len(result["clique"]) == 2, "cycle")
    check(solve([set(range(5)) - {i} for i in range(5)])["count"] == 5, "complete")
    check(score([[0.0], [0.0]], 2)["count"] == 1, "identical")
    # The binary float 0.02 lies strictly above 1/50.
    check(score([[0.0], [0.02]], 2)["count"] == 2, "exact threshold")
    check(score([[0.0], [0.25]], 25)["count"] == 1, "closed tolerance")
    tight = score([[0.0], [0.25]], 25, [[0.0], [0.5]])
    check(tight["sensitivity"] == [1, 2], "step larger than tolerance")


def solve(edges):
    """Precolour a greedy clique, then exhaust all smaller budgets up to success."""
    vertices = set(range(len(edges)))
    check(vertices and all(i not in e and e <= vertices and
          all(i in edges[j] for j in e) for i, e in enumerate(edges)), "graph")
    clique = []
    for first in range(len(edges)):
        trial = [first]
        left = edges[first].copy()
        while left:
            pick = max(left, key=lambda x: (len(edges[x] & left), len(edges[x]), -x))
            trial.append(pick)
            left &= edges[pick]
        if len(trial) > len(clique):
            clique = trial
    calls = 0

    def search(groups, remaining, budget):
        nonlocal calls
        calls += 1
        if not remaining:
            return [sorted(g) for g in groups]
        def available(i):
            return [g for g in groups if edges[i].isdisjoint(g)]
        i = min(remaining, key=lambda x: (len(available(x)), -len(edges[x]), x))
        for g in available(i):
            g.add(i)
            answer = search(groups, remaining - {i}, budget)
            g.remove(i)
            if answer is not None:
                return answer
        if len(groups) < budget:
            return search(groups + [{i}], remaining - {i}, budget)
        return None

    for k in range(len(clique), len(edges) + 1):
        partition = search([{i} for i in clique], vertices - set(clique), k)
        if partition is not None:
            check(sorted(sum(partition, [])) == list(range(len(edges))) and len(partition) == k,
                  "incomplete partition")
            check(all(j not in edges[i] for g in partition for i, j in combinations(g, 2)), "colour")
            check(all(j in edges[i] for i, j in combinations(clique, 2)), "clique")
            return dict(count=k, bits=(k-1).bit_length(), partition=partition,
                        clique=clique, calls=calls)
    raise ArithmeticError("no colour assignment")


def score(current, twice_percent, previous=None):
    """Use a common binary denominator. The cutoff is twice_percent / 100."""
    values = current + ([] if previous is None else previous)
    check(all(len(row) == len(values[0]) > 0 for row in values), "coordinates")
    pairs = [[x.as_integer_ratio() for x in row] for row in values]
    scale = max(q for row in pairs for _, q in row)
    def integers(row):
        check(all(scale % q == 0 for _, q in row), "inexact rescaling")
        return [p * (scale // q) for p, q in row]
    data = [integers(row) for row in pairs]
    def distance(i, j):
        return max(abs(a-b) for a,b in zip(data[i], data[j], strict=True))
    n = len(current)
    gap = {(i,j):100*distance(i,j) - twice_percent*scale for i,j in combinations(range(n), 2)}
    def at(offset):
        edges = [set() for _ in range(n)]
        for (i,j), v in gap.items():
            if v > offset:
                edges[i].add(j)
                edges[j].add(i)
        return solve(edges)
    result = at(0)
    result["margin"] = min(map(abs, gap.values())) / (100*scale)
    if previous is not None:
        check(len(previous) == n, "paired grids")
        step = max(distance(i, i+n) for i in range(n))
        result["step"] = step / scale
        result["sensitivity"] = [at(200*step)["count"], at(-200*step)["count"]]
        check(result["sensitivity"][0] <= result["count"] <= result["sensitivity"][1],
              "sensitivity")
    return result
