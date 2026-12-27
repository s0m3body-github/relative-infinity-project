"""Exact source subspaces and single-symbol disturbances before and after feedback."""
from . import wire as w


def rank(rows):
    pivots = {}
    for value in rows:
        while value:
            high = value.bit_length()
            if high not in pivots:
                pivots[high] = value
                break
            value ^= pivots[high]
    return len(pivots)


def fingerprint(word):
    sums = [w.ZERO,w.ZERO]
    for j,z in enumerate(word):
        sums[j%2] = w.plus(sums[j%2],z)
    return sums


def passive(n):
    ranks,pooled,defects = [],[],[]
    flags = []
    for kind in ("arms","through"):
        world = w.World(kind,n,1,w.basis(kind,n))
        y = w.circuit(world,[w.ZERO]*(n+3))
        v = y[:n]
        tests = fingerprint(v)
        ranks.append(rank(x for z in v for x in z))
        pooled.append(rank(w.pool(z) for z in v))
        defects.append(rank(a for a,b in tests))
        if any(a!=b for a,b in tests) or any(t!=w.ZERO for t in y[n:]):
            flags.append(kind)
    if ranks!=[2*n-4,2*n-2] or pooled!=[n-2]*2 or defects!=[0,2]:
        flags.append("dimension")
    # Through prefix passes both zero tests with probability 2**(-defects[1]).
    total = 2<<defects[1]
    return dict(n=n,ranks=ranks,pooled=pooled,defects=defects,
                success=[total-1,total],flags=flags)


def majority(a,b,c):
    return (a&b)|(b&c)|(c&a)


def fault(n,N):
    if n>N:
        raise ValueError(n)
    # Three possible nonzero substitutions in each slot. All other slots intact.
    faults = [(5<<(3*t),6<<(3*t)) for t in range(N+3)]
    ones = (1<<(3*len(faults)))-1
    wrong = short = twice = samples = 0
    flags = []
    for kind in ("arms","through"):
        desired = (ones,0) if kind=="arms" else (0,ones)
        seed = w.basis(kind,n)
        clean = w.circuit(w.World(kind,n,1,seed),[(ones,0)]*len(faults))
        for early in (False,True):
            world = w.World(kind,n,1,seed)
            terminal = w.Terminal()
            observed = []
            touched = 0
            for t,err in enumerate(faults):
                before,after = (err,w.ZERO) if early else (w.ZERO,err)
                drive,arrival = terminal.react(w.plus(world.incoming(),before),(ones,0))
                world.step(drive)
                read = w.plus(arrival,after)
                observed.append(read)
                # The original error can precede the first unambiguous pilot.
                deviation = w.plus(read,clean[t])
                expected = faults[t]
                if early and t>=n:
                    old = faults[t-n]
                    expected = w.plus(expected,old[::-1] if kind=="through" else old)
                if deviation!=expected or (t>=n and clean[t]!=desired):
                    flags.append([kind,t,early])
                bad = deviation[0]|deviation[1]
                twice += (bad & touched).bit_count()
                touched |= bad
            for ref,channel in zip(desired,zip(*observed)):
                wrong += (ref^majority(*channel[-3:])).bit_count()
                short += (ref^(channel[-1] & channel[-2])).bit_count()
            samples += ones.bit_count()
    if wrong or not short or not twice:
        flags.append("majority controls")
    return dict(n=n,deadline=N,wrong=wrong,samples=samples,double_hit=twice,
                two_read_and_errors=short,flags=flags)
