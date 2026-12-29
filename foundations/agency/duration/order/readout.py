"""Read the public CSV and calibrate only on repeated tasks."""
from collections import Counter, defaultdict
from dataclasses import dataclass
import csv
from hashlib import sha256
from itertools import product
import json
from math import fsum, isfinite
from pathlib import Path
from statistics import fmean
from zipfile import ZipFile

HERE = Path(__file__).parent
CSV_SHA = '1860b6f109201fa093962695c14dedf8ec8bf731bcbe2c53f5e2e1abb5b8896f'
PEOPLE = tuple(f'p{i:02}' for i in range(1, 21))
ORDERS = ('CC', 'CM', 'MC', 'MM')
READOUTS = ('second', 'whole', 'first')
PRICES = {'storage': 0., 'item': 4*(53.93-16.44)}
MODELS = (*PRICES, *READOUTS)


@dataclass(frozen=True)
class Trial:
    block: int
    index: int
    order: str
    size: int
    a: int
    b: int
    first: float
    second: float
    irt: float | None
    hit1: bool
    hit2: bool

    @property
    def whole(self):
        return self.first+self.second

    @property
    def correct(self):
        return self.hit1 and self.hit2


def required(task, letters, target):
    return int(target in letters) if task == 'M' else int(int(target) % 2 == 0)


def number(value):
    x = float(value.replace(',', '.'))
    if not isfinite(x):
        raise ValueError('nonfinite reading')
    return x


def report(row, score):
    if row['Task1'] != row['Task2'] and not score:
        return None
    return number(row['IRT'])


def source(path):
    if path.suffix == '.zip':
        with ZipFile(path) as z:
            data = z.read('Data.csv')
    else:
        data = path.read_bytes()
    if sha256(data).hexdigest() != CSV_SHA:
        raise ValueError('Data.csv differs from the OSF deposit')
    return csv.DictReader(data.decode('utf-8-sig').splitlines(), delimiter=';')


def person(path, pid, score=False):
    trials, issues = [], Counter()
    for r in source(path):
        if int(r['Participant']) != int(pid[1:]):
            continue
        order = ''.join({'1': 'C', '2': 'M'}[r['Task'+i]] for i in '12')
        size, a, b = map(int, (r['SetSize'], r['T1Cond'], r['T2Cond']))
        hits = []
        targets = []
        for i, task, cond in zip('12', order, (a, b)):
            target = r['Task'+i+('_Letter' if task == 'M' else '_Digit')]
            if required(task, r['Set'], target) != cond:
                issues['stimulus'+i] += 1
            targets.append(target)
            hit = int(r['Hit'+i])
            if (int(r['RespT'+i]) == cond) != hit:
                issues['hit'+i] += 1
            hits.append(bool(hit))
        if all(hits) != int(r['TrialCor']):
            issues['correct'] += 1
        if int(r['Switch']) != int(order[0] != order[1]):
            issues['switch'] += 1
        if len(set(r['Set'])) != size or len(r['Set']) != size:
            issues['letters'] += 1
        if targets[0] == targets[1]:
            issues['repeat_target'] += 1
        trial = Trial(int(r['block']), int(r['i']), order, size, a, b,
                      number(r['RT1']), number(r['RT2']), report(r, score), *hits)
        if trial.irt is not None and not 0 <= trial.irt <= 2000:
            issues['scale'] += 1
        if min(trial.first, trial.second) <= 0:
            issues['latency'] += 1
        trials.append(trial)
    design = Counter(product(range(1, 9), ORDERS, (2, 6), (0, 1), (0, 1)))
    actual = Counter((r.block, r.order, r.size, r.a, r.b) for r in trials)
    if actual != design:
        issues['design'] = sum((design-actual).values()) + sum((actual-design).values())
    if Counter((r.block, r.index) for r in trials) != Counter(product(range(1, 9), range(1, 33))):
        issues['index'] += 1
    return trials, dict(issues)


def contrast(cells):
    return (cells['CM', 6]-cells['CM', 2])-(cells['MC', 6]-cells['MC', 2])


def means(trials, key):
    groups = defaultdict(list)
    for r in trials:
        groups[r.order, r.size].append(getattr(r, key))
    return {k: fmean(v) for k, v in groups.items()}


def fit(groups):
    xx, xy = [], []
    for pairs in groups:
        mx, my = map(fmean, zip(*pairs))
        for x, y in pairs:
            xx.append((x-mx)**2)
            xy.append((x-mx)*(y-my))
    return max(0., fsum(xy)/fsum(xx)) if fsum(xx) else 0.


def forecast(trials):
    slopes, changes = {}, {}
    for key in READOUTS:
        groups = defaultdict(list)
        for r in trials:
            if r.order in ('CC', 'MM'):
                groups[r.order, r.size, r.a, r.b].append((getattr(r, key), r.irt))
        slopes[key] = fit(groups.values())
        changes[key] = contrast(means(trials, key))
    return dict(slopes=slopes, changes=changes,
                forecasts={**PRICES, **{k: changes[k]*slopes[k] for k in READOUTS}})


def seal(records):
    # Stable canonicalization independent of formatting of JSON floating-point data.
    lines = [','.join([pid, *[format(records[pid]['forecasts'][m], '.8f') for m in MODELS]])
             for pid in PEOPLE]
    return sha256(('\n'.join(lines)+'\n').encode()).hexdigest()
