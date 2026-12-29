"""Paired order predictions and exclusion checks, fixed after the initial analysis."""
from collections import defaultdict
from itertools import combinations, permutations, product
from decimal import Decimal
from statistics import fmean
from pathlib import Path
import sys
import json

import numpy as np
from . import readout as r, score as s

SUBSETS = ('all', 'limited', 'CM', 'MC', 'adjacent', 'correct', 'trimmed')
GROUPS = ('person', 'size', 'switch', 'cross', 'order', 'second', 'order_size')
RULES = ('sim', 'pre', *(''.join(i) for i in permutations('012')))
# From the article, in order: switch effect, its F, size effect, its F, interaction F.
PAPER = (76., 122.17, 81., 78.97, 1.09, 45., 32.01, 40., 17.82, .02, 3.9)
UNITS = (.5, .005, .5, .005, .005, .5, .005, .5, .005, .005, .05)


def direction(a, b):
    # Times as exact decimals, including objective ties.
    diff = Decimal(str(a.second))-Decimal(str(b.second))
    whole = diff+Decimal(str(a.first))-Decimal(str(b.first))
    return (1 if diff > 0 else -1) if diff*whole < 0 else 0


def credit(sign, x, y):
    return .5 if x == y else float(sign*(x-y) > 0)


def subsets(a, b, retained):
    kinds = ['all', a.order]
    if abs(a.block-b.block) == 1:
        kinds.append('adjacent')
    if a.correct and b.correct:
        kinds.append('correct')
        if max(a.whole, b.whole) <= 1800:
            kinds.append('limited')
    if a in retained and b in retained:
        kinds.append('trimmed')
    return kinds


def ranks(trials):
    cells = defaultdict(dict)
    retained = set(s.trimmed([t for t in trials if t.correct]))
    for t in trials:
        if t.order in ('CM', 'MC'):
            cells[t.order, t.a, t.b, t.size][t.block-1] = t
    assert len(cells) == 16 and all(len(c) == 8 for c in cells.values())
    counts = {k: [0]*8 for k in SUBSETS}
    total, ties = dict.fromkeys(SUBSETS, 0), dict.fromkeys(SUBSETS, 0)
    for c in cells.values():
        for i, j in combinations(range(8), 2):
            a, b = c[i], c[j]
            sign = direction(a, b)
            if not sign:
                continue
            for key in subsets(a, b, retained):
                total[key] += 1
                ties[key] += int(a.irt == b.irt)
                for offset in range(8):
                    counts[key][offset] += credit(sign, c[(i+offset)%8].irt, c[(j+offset)%8].irt)
    return {k: dict(n=total[k], ties=ties[k], points=counts[k]) for k in SUBSETS}


def mask(values, valid, ddof, upper, rule):
    keep = valid.copy()
    for ids in (([0, 1, 2],) if rule in ('sim', 'pre') else ([int(i)] for i in rule)):
        base = values if rule == 'pre' else values[keep]
        if len(base) <= ddof:
            continue
        x = base[:, ids]
        deviations = values[:, ids]-x.mean(axis=0)
        if not upper:
            deviations = np.abs(deviations)
        keep &= (deviations <= 3*x.std(axis=0, ddof=ddof)).all(axis=1)
    return keep


def exclusion(trials):
    values = np.array([[t.first, t.second, t.irt] for t in trials])
    correct = np.array([t.correct for t in trials])
    # CC2 CC6 CM2 CM6 MC2 MC6 MM2 MM6
    pos = np.array([2*r.ORDERS.index(t.order)+int(t.size == 6) for t in trials])
    partitions = {}
    for kind in GROUPS:
        groups = defaultdict(list)
        for i, t in enumerate(trials):
            sw = t.order[0] != t.order[1]
            key = dict(person=1, size=t.size, switch=sw, cross=(sw, t.size), order=t.order,
                       second=t.order[1], order_size=(t.order, t.size))[kind]
            groups[key].append(i)
        partitions[kind] = [np.array(idx) for idx in groups.values()]
    results = {}
    for group, ddof, upper, rule in product(GROUPS, (0, 1), (False, True), RULES):
        ok = correct.copy()
        for ids in partitions[group]:
            ok[ids] = mask(values[ids], correct[ids], ddof, upper, rule)
        labels = pos[ok]
        counts = np.bincount(labels, minlength=8).reshape(4, 2)
        if not counts.all():
            continue
        code = '-'.join([group, str(ddof), 'upper' if upper else 'both', rule])
        v = [int(ok.sum())]
        for col in (1, 2):
            sums = np.bincount(labels, weights=values[ok, col], minlength=8).reshape(4, 2)
            cell = sums/counts
            for equal in (False, True):
                def average(a, b):
                    if equal:
                        return (cell[a]+cell[b])/2
                    return (sums[a]+sums[b])/(counts[a]+counts[b])
                a, b = average(0, 3)
                c, d = average(1, 2)
                v.extend([(c+d-a-b)/2, (b+d-a-c)/2, d-c-b+a])
        v.append(float(np.diff(cell[1])[0]-np.diff(cell[2])[0]))
        results[code] = v
    # Compare the first implementation with a separate vectorized implementation.
    kept = s.trimmed([t for t in trials if t.correct])
    z = results['person-1-both-sim']
    assert z[0] == len(kept) and abs(z[-1]-s.delta(kept)) < 1e-8
    for start, key in ((1, 'second'), (7, 'irt')):
        ref = s.factors(kept, lambda t: getattr(t, key))
        np.testing.assert_allclose(z[start:start+3], list(ref.values()), atol=1e-8, rtol=0.)
    return results


def evaluate(path, pid):
    trials, issues = r.person(path, pid, score=True)
    if issues:
        raise ValueError(issues)
    return dict(ranks=ranks(trials), filters=exclusion(trials),
                correct=sum(t.correct for t in trials), flags=[])


def rank_summary(rows, key):
    rows = [z['ranks'][key] for z in rows if z['ranks'][key]['n']]
    support = [z['n'] for z in rows]
    shifts = [[z['points'][i]/z['n'] for z in rows] for i in range(8)]
    rates = shifts[0]
    return dict(**s.interval(rates, .975), pairs=sum(support), support=[min(support), max(support)],
                ties=sum(z['ties'] for z in rows), above=sum(v > .5 for v in rates),
                deleted=s.sensitivity(rates)['delete'], shifted=[fmean(x) for x in shifts[1:]])


def summarize_filters(rows):
    correct = sum(row['correct'] for row in rows)
    common = set.intersection(*(set(z['filters']) for z in rows))
    matches, counts, contrasts = [], 0, []
    mins, maxes = np.full(11, np.inf), np.full(11, -np.inf)
    for k in sorted(common):
        x = np.array([z['filters'][k] for z in rows])
        contrasts.append(float(x[:, -1].mean()))
        for i, mode in ((1, 'pooled'), (4, 'equal')):
            values = []
            for start in (i, i+6):
                a = x[:, start:start+3]
                mean = a.mean(axis=0)
                f = len(a)*mean**2/a.var(axis=0, ddof=1)
                values.extend((mean[0], f[0], mean[1], f[1], f[2]))
            values.append(100*(1-x[:, 0].sum()/correct))
            ok = np.abs(np.array(values)-PAPER) <= np.array(UNITS)+1e-10
            mins = np.minimum(values, mins)
            maxes = np.maximum(values, maxes)
            counts += int(ok[-1])
            if ok.all():
                matches.append(dict(rule=k, average=mode, n=int(x[:, 0].sum()),
                                    statistics=[float(y) for y in values], contrast=contrasts[-1]))
    return dict(pipelines=2*len(common), planned=2*len(GROUPS)*4*len(RULES),
                rounded_fraction_hits=counts, all_hits=matches,
                range=[min(contrasts), max(contrasts)], minima=mins.tolist(), maxima=maxes.tolist())


def combine(records):
    rows = [records[p] for p in r.PEOPLE]
    ranks = {k: rank_summary(rows, k) for k in SUBSETS}
    return dict(ranks=ranks, favors_second=all(ranks[k]['interval'][0] > .5 for k in ('all', 'limited')),
                filters=summarize_filters(rows))


if __name__ == '__main__':
    print(json.dumps(combine({p: evaluate(Path(sys.argv[1]), p) for p in r.PEOPLE}),
                     indent=2, allow_nan=False))
