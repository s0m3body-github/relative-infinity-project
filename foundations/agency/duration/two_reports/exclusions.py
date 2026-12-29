"""Second reading of the authors' filters, using scalar statistics per cell."""
from collections import defaultdict
from statistics import mean, stdev
import numpy as np


PRINTED = {
    "scale": [15.2, 3.2, 0.9], "1A": [12.07, 2.67, .30], "1B": [10.42, 2.36, .30],
    "1C": [13.22, 2.89, .36], "2A": [14.22, 3.22, .38], "2B": [13.77, 2.75, 1.68],
    "2C": [10.65, 3.13, .71],
}


def level(exp, f, i):
    if exp == "scale":
        return f["S2Diff"][i]
    if exp == "1C":
        return f["S1"][i] in (2, 3)
    if exp == "2C":
        return f["S1Level"][i] in (37, 53)
    stim = "S2" if exp in ("1A", "1B") else "S1"
    k = f[stim+"Level"][i]
    sign = f[stim+"Sign"][i]
    if sign == 1 and k in (13, 15, 17, 19, 21, 23):
        k -= 12
    elif sign != 2 or k not in (1, 3, 5, 7, 9, 11):
        raise ValueError("Unexpected level or sign")
    if exp == "2A":
        return {1: 0, 3: 0, 5: 1, 7: 1, 9: 2, 11: 2}[k]
    return k in (7, 9, 11)


def audit(exp, f):
    cells = defaultdict(list)
    counts = defaultdict(lambda: [0]*4)
    retained = np.zeros(len(f["Participant"]), bool)
    for i, p in enumerate(f["Participant"]):
        counts[p][0] += 1
        if f["Hit1"][i] == f["Hit2"][i] == 1:
            counts[p][1] += 1
            cells[p, f["SOA"][i], level(exp, f, i)].append(i)
    for (p, _, _), indices in cells.items():
        valid = set(indices)
        for key in ("RT1", "RT2"):
            values = [float(f[key][i]) for i in indices]
            m, s = mean(values), stdev(values)
            for i, v in zip(indices, values):
                inside = m-3*s < v < m+3*s if exp == "scale" else m-3*s <= v <= m+3*s
                if not inside:
                    valid.discard(i)
        counts[p][2] += len(valid)
        for i in valid:
            gap = f["IRI"][i] if exp == "scale" else f["timeR2"][i] - f["timeR1"][i]
            if gap > 100:
                retained[i] = True
                counts[p][3] += 1
    n = np.array(list(counts.values()))
    total = n.sum(axis=0)
    fractions = -100*np.diff(n)/n[:, :-1]
    pooled = -100*np.diff(total)/total[:-1]
    digits = 1 if exp == "scale" else 2
    possible = [any(round(100*i/k, digits) == pct for i in range(k+1))
                for k, pct in zip(total[:-1].tolist(), PRINTED[exp])]
    return retained, dict(counts=total.tolist(), printed=PRINTED[exp],
                          pooled=pooled.tolist(), average=fractions.mean(axis=0).tolist(),
                          possible_at_pooled_denominator=possible)
