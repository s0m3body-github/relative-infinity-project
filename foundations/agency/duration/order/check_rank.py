"""Separate raw-table calculation of the two rank scores and exploratory robustness checks."""
from collections import defaultdict
import csv
from fractions import Fraction
from itertools import combinations
import json
from math import comb, sqrt
from pathlib import Path
from statistics import mean, stdev
import sys
from scipy.stats import t


def check(path):
    groups = defaultdict(list)
    with path.open(encoding='utf-8-sig') as f:
        for x in csv.DictReader(f, delimiter=';'):
            if x['Task1'] == x['Task2']:
                continue
            person = int(x['Participant'])
            labels = tuple(x[k] for k in ('Task1', 'Task2', 'SetSize', 'T1Cond', 'T2Cond'))
            a, b, answer = (Fraction(x[k].replace(',', '.')) for k in ('RT1', 'RT2', 'IRT'))
            total = a+b+200
            groups[person, labels].append((b, total, answer, x['TrialCor']=='1' and total <= 2000))
    assert len(groups) == 320 and all(len(g) == 8 for g in groups.values())
    results = {}
    for selected in (False, True):
        for margin in (0, Fraction(1000, 60)):
            awards = defaultdict(list)
            for (p, _), trials in groups.items():
                for (b1, t1, y1, ok1), (b2, t2, y2, ok2) in combinations(sorted(trials), 2):
                    if selected and not (ok1 and ok2):
                        continue
                    # Sorted by second latency. Keep the opposite ordering of elapsed time.
                    if b2-b1 > margin and t1-t2 > margin:
                        awards[p].append(1 if y1 == y2 else 2*int(y2 > y1))
            assert len(awards) == 20
            rates = [Fraction(sum(points), 2*len(points)) for points in awards.values()]
            pos, neg = sum(q > .5 for q in rates), sum(q < .5 for q in rates)
            n = pos+neg
            tail = Fraction(2*sum(comb(n,k) for k in range(min(pos, neg)+1)), 2**n)
            values = list(map(float, rates))
            def lower(v):
                return mean(v)-float(t.ppf(.9875, len(v)-1))*stdev(v)/sqrt(len(v))
            deleted = [lower(values[:j]+values[j+1:]) for j in range(len(values))]
            label = ('limited' if selected else 'all')+('_margin' if margin else '')
            results[label] = dict(pairs=sum(map(len, awards.values())), mean=float(mean(rates)),
                                  lower=lower(values), above=pos, below=neg, sign_p=min(1., float(tail)),
                                  deletion_lower=[min(deleted), max(deleted)],
                                  deletions_above=sum(z > .5 for z in deleted))
    return results


if __name__ == '__main__':
    print(json.dumps(check(Path(sys.argv[1])), indent=2))
