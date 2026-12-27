"""Plan a fixed selector and score it against inaccessible preparations."""
from functools import lru_cache
from math import comb, sqrt

SIZE = 10
BASE = 16**SIZE
LEVEL = [15**d * 16**(SIZE-d) for d in range(1,SIZE+1)]


def quantum(level):
    return .5+level/BASE/(2*sqrt(2))


def schedule(records,flips=0):
    # Units of one percent for independent damage to a calibration bit.
    den = 200*BASE
    weights = []
    for level in LEVEL:
        top = 100*BASE+(100-2*flips)*level
        fail = den-top
        v = fail**records
        row = []
        for j in range(records+1):
            row.append(v)
            v = (v//fail)*top
        weights.append(row)
    return list(zip(*weights)),den**records


def use(masses):
    # Conditional mean visibility above 1/sqrt(2). Keep integer signs.
    value = sum(m*l for m,l in zip(masses,LEVEL))
    return 2*value*value>(sum(masses)*BASE)**2


@lru_cache(None)
def law(k,damage=0):
    # Calibrate the decision once in advance, regardless of actual faults.
    initial,den = schedule(k)
    installed = [int(use(y)) for y in initial]
    assert installed==sorted(installed)
    threshold = installed.index(1) if any(installed) else k+1
    mass,den = (schedule(k,damage) if damage else (initial,den))
    turns = [0]*SIZE
    refit = [0]*SIZE
    for j,row in enumerate(mass):
        informed = use(row)
        for i,v in enumerate(row):
            a = comb(k,j)*v
            if installed[j]:
                turns[i] += a
            if informed:
                refit[i] += a
    assert all(0<=v<=den for v in turns+refit)
    probs = [x/den for x in turns]
    action = [quantum(x) for x in LEVEL]
    avg = sum(action)/SIZE

    def choose(ps,games):
        return .75+sum(p*(g-.75) for p,g in zip(ps,games))/SIZE

    # Minimal number of common-depth states for the threshold, including
    # saturated outcomes. No uncharged access to earlier calibration bits.
    states = min(threshold+1,k-threshold+2)
    return dict(k=k,damage=damage,threshold=threshold,states=states,
                trained=choose(probs,action),informed=sum(max(.75,g) for g in action)/SIZE,
                adjust=choose([v/den for v in refit],action),
                reversed=choose(probs,action[::-1]),redraw=choose(probs,[avg]*SIZE),
                fixed=max(.75,avg),always=avg,enable=probs)


def check(k,damage=0):
    row = law(k,damage)
    flags = []
    if not row["trained"]<=row["adjust"]+1e-12 or not row["adjust"]<=row["informed"]+1e-12:
        flags.append("bounds")
    if row["redraw"]>row["fixed"]+1e-12:
        flags.append("redraw")
    if damage==0 and min(row["trained"]-row["fixed"],row["trained"]-law(max(k-1,0))["trained"])<-1e-12:
        flags.append("more records")
    if k==16 and (row["threshold"]==0 or row["threshold"]>k):
        flags.append("blind")
    return dict(flags=flags,**row)
