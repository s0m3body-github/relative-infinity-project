"""Reproduce the timing contrasts from the original CSV. Only aggregate outputs are printed."""
from collections import defaultdict
from decimal import Decimal
from functools import lru_cache
import json
from math import sqrt
from pathlib import Path
from statistics import fmean, stdev
import sys

from . import readout as r

COMMITMENT = '0b46f1073bfcac6015e868648d9b4de67bcc415bcd80d0115ec502860a119ecf'
KEYS = ('first', 'second', 'irt')
WIDTHS = (5, 10, 20)


def match(z, width):
    """Match one design cell without inspecting the reports. Input is in trial order."""
    small = [i for i, t in enumerate(z) if t.size == 2]
    large = [i for i, t in enumerate(z) if t.size == 6]
    times = [Decimal(str(t.second)) for t in z]

    @lru_cache(None)
    def best(k, used):
        if k == len(small):
            return 0, Decimal(0), ()
        i = small[k]
        answer = best(k+1, used)
        for pos, j in enumerate(large):
            d = abs(times[i]-times[j])
            if used & (1 << pos) or d > width:
                continue
            n, cost, pairs = best(k+1, used | (1 << pos))
            answer = min(answer, (n-1, cost+d, ((i, j),)+pairs))
        return answer

    return best(0, 0)[2]


def match_effect(trials, width):
    groups = defaultdict(list)
    for t in sorted(trials, key=lambda x: (x.block, x.index)):
        if t.order in ('CM', 'MC'):
            groups[t.order, t.a, t.b].append(t)
    changes = {'CM': [], 'MC': []}
    distances = []
    for (order, _, _), cell in groups.items():
        pairs = match(cell, width)
        assert len({i for pair in pairs for i in pair}) == 2*len(pairs)
        for i, j in pairs:
            changes[order].append(cell[j].irt-cell[i].irt)
            distances.append(abs(cell[j].second-cell[i].second))
    return dict(pairs=len(distances), distance=sum(distances),
                max_distance=max(distances, default=0.),
                effect=(fmean(changes['CM'])-fmean(changes['MC'])
                        if all(changes.values()) else None))


def trimmed(correct):
    bounds = {}
    for key in KEYS:
        values = [getattr(t, key) for t in correct]
        bounds[key] = (fmean(values), 3*stdev(values))
    return [t for t in correct if all(abs(getattr(t, k)-m) <= w for k, (m, w) in bounds.items())]


def delta(trials, key='irt'):
    cells = r.means(trials, key)
    if any((order, size) not in cells for order in ('CM', 'MC') for size in (2, 6)):
        return None
    return r.contrast(cells)


def factors(trials, value):
    """Original 2 x 2 comparison, pooling trials within each participant cell."""
    cells = defaultdict(list)
    for t in trials:
        switch = t.order[0] != t.order[1]
        cells[switch, t.size].append(value(t))
    a, b, c, d = [fmean(cells[k]) for k in ((False, 2), (False, 6), (True, 2), (True, 6))]
    return {'switch': ((c+d)-(a+b))/2, 'size': ((b+d)-(a+c))/2, 'interaction': d-c-b+a}


def evaluate(path, pid, frozen):
    z, issues = r.person(path, pid, score=True)
    if issues or r.forecast(z)['forecasts'] != frozen:
        raise ValueError(f'Input or forecast changed for {pid}')
    correct = [t for t in z if t.correct]
    paper = trimmed(correct)
    diffs = {}
    for key in KEYS:
        a = r.means(z, key)
        diffs[key] = {o: a[o, 6]-a[o, 2] for o in r.ORDERS}
    observed = dict(all=delta(z), correct=delta(correct), trimmed=delta(paper))
    split = [delta([t for t in z if (t.a == t.b) == same]) for same in (True, False)]
    blocks = [delta([t for t in z if t.block == b]) for b in range(1, 9)]
    assert abs(fmean(blocks)-observed['all']) < 1e-8
    assert abs(fmean(split)-observed['all']) < 1e-8
    return dict(observed=observed, predictions=frozen, effects=diffs, split=split, blocks=blocks,
                counts=dict(n=len(z), wrong_first=sum(not t.hit1 for t in z),
                            wrong_second=sum(not t.hit2 for t in z), correct=len(correct),
                            retained=len(paper)),
                paper=dict(second=factors(paper, lambda t: t.second),
                           irt=factors(paper, lambda t: t.irt), error=factors(z, lambda t: 100*(1-t.hit2))),
                matched={str(w): match_effect(z, w) for w in WIDTHS}, flags=[])


def interval(x, confidence=.95):
    from scipy.stats import t
    n = len(x)
    if n < 2:
        return dict(n=n, mean=x[0] if n else None, interval=None)
    m = fmean(x)
    rad = float(t.ppf((1+confidence)/2, n-1))*stdev(x)/sqrt(n)
    return dict(n=n, mean=m, interval=[m-rad, m+rad])


def sensitivity(x):
    import numpy as np
    # Resample whole participants. Reusing the index schedule preserves pairing.
    rng = np.random.default_rng(20261229)
    means = np.mean(np.asarray(x)[rng.integers(len(x), size=(50000, len(x)))], axis=1)
    leave = [fmean(x[:j]+x[j+1:]) for j in range(len(x))]
    return dict(bootstrap95=np.quantile(means, [.025, .975]).tolist(), delete=[min(leave), max(leave)])


def loss(actual, predictions):
    scores, errors, gains = {}, {}, {}
    for m in r.MODELS:
        e = [y-p[m] for y, p in zip(actual, predictions, strict=True)]
        errors[m] = list(map(abs, e))
        scores[m] = dict(predicted=fmean(p[m] for p in predictions), bias=fmean(e), mae=fmean(errors[m]))
    for m in ('storage', 'whole'):
        gain = [a-b for a, b in zip(errors[m], errors['second'])]
        gains[m] = dict(**interval(gain, .975), **sensitivity(gain), wins=sum(v > 0 for v in gain))
    return dict(observed={**interval(actual), **sensitivity(actual)}, models=scores, gains=gains,
                favor_second=all(z['interval'][0] > 0 for z in gains.values()))


def combine(rows):
    assert set(rows) == set(r.PEOPLE)
    data = [rows[p] for p in r.PEOPLE]
    scores = {}
    for name in ('all', 'correct', 'trimmed'):
        valid = [z for z in data if z['observed'][name] is not None]
        scores[name] = loss([z['observed'][name] for z in valid], [z['predictions'] for z in valid])
    counts = {k: sum(z['counts'][k] for z in data) for k in data[0]['counts']}
    effects = {k: {o: interval([z['effects'][k][o] for z in data]) for o in r.ORDERS}
               for k in KEYS}
    paper = {}
    for k in ('second', 'irt', 'error'):
        paper[k] = {}
        for factor in ('switch', 'size', 'interaction'):
            x = [z['paper'][k][factor] for z in data]
            paper[k][factor] = dict(effect=fmean(x), F=len(x)*(fmean(x)/stdev(x))**2)
    matched = {}
    for w in WIDTHS:
        stats = [z['matched'][str(w)] for z in data]
        count = sum(x['pairs'] for x in stats)
        matched[str(w)] = dict(**interval([x['effect'] for x in stats if x['effect'] is not None]),
                               pairs=count, max_distance=max(x['max_distance'] for x in stats),
                               mean_distance=sum(x['distance'] for x in stats)/count if count else None)
    return dict(forecast=COMMITMENT, counts=counts, effects=effects, scores=scores,
                matched=matched, paper=paper,
                split=[interval([z['split'][i] for z in data]) for i in range(2)],
                blocks=[interval([z['blocks'][i] for z in data]) for i in range(8)])


def reproduce(path):
    predictions = {}
    for pid in r.PEOPLE:
        z, issues = r.person(path, pid)
        if issues:
            raise ValueError(issues)
        predictions[pid] = r.forecast(z)
    if r.seal(predictions) != COMMITMENT:
        raise ValueError('Forecast digest mismatch')
    return combine({p: evaluate(path, p, predictions[p]['forecasts']) for p in r.PEOPLE})


if __name__ == '__main__':
    print(json.dumps(reproduce(Path(sys.argv[1])), indent=2, allow_nan=False))
