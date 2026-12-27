"""Two translating tracks. Keys are comoving coordinates on a ring."""
from collections import Counter
from itertools import product

N = 1024
BITS = (0, 1)


def flight(colours, left, right, d, spin, mode="normal", delay=0, slot=None):
    """Return audit snapshots and the sole local reading, then undo every gate."""
    k = len(colours)
    assert len(left) == len(right) == k <= 8 and abs(delay) <= 8
    stop = 24 + 32*(k+1) + 18
    pos = 4*d
    tracks = {1: {}, -1: {}}
    for i, (b, a, c) in enumerate(zip(colours+(0, 0), left+(0, 1), right+(0, 0))):
        length = 24 + 32*i
        tag = i >= k
        offset = delay if not tag and slot in (None, i) else 0
        tracks[1][(-length+8*a) % N] = (b, False)
        if mode != "one" or tag:
            tracks[-1][(length+8*c+offset) % N] = (b, tag)

    read = spare = 0

    def state():
        return spin, read, spare, tracks[1].copy(), tracks[-1].copy()

    def touch(v, t):
        nonlocal spin
        lane = tracks[v]
        x = (pos-v*t) % N
        if x in lane:
            old, tag = lane[x]
            lane[x] = spin, tag
            spin = old

    def report(t):
        nonlocal read
        message, tagged = tracks[-1].get((t-8) % N, (0, False))
        if tagged and mode != "mute":
            read ^= message

    def perturb():
        nonlocal spin, spare
        if mode == "flip":
            spin ^= 1
        if mode == "blank":
            spin, spare = spare, spin

    initial = state()
    order = (-1, 1) if mode == "reverse" else (1, -1)
    history = []
    for t in range(1, stop+1):
        for v in order:
            if mode != "arrival":
                touch(v, t-1)
            touch(v, t)
            if v == -1:
                report(t)
        if 42 <= t < 42+32*k and (t-42) % 32 == 0:
            history.append(spin)
        if t == 42+32*(k-1):
            perturb()
    observation = read

    for t in range(stop, 0, -1):
        if t == 42+32*(k-1):
            perturb()
        for v in reversed(order):
            if v == -1:
                report(t)
            touch(v, t)
            if mode != "arrival":
                touch(v, t-1)
    assert state() == initial
    return tuple(history), observation


def encode(left, d, colours, labels):
    return tuple(a ^ d ^ b ^ h for a, b, h in zip(left, colours, labels))


def margins(tables, h, left, right, d, spin):
    memory = d, spin
    tables[h].update(((0, left, right), (1, memory, left), (2, memory, right)))


def scan(colours, seed):
    """Extreme source within each complement orbit, including both d values."""
    tables = Counter(), Counter()
    hits = 0
    for h, d, m, invert in product(BITS, repeat=4):
        left = tuple(x ^ invert for x in seed)
        right = encode(left, d, colours, (h,)*len(seed))
        margins(tables, h, left, right, d, m)
        trace, reading = flight(colours, left, right, d, m)
        value = m
        for a, c, b, kept in zip(left, right, colours, trace):
            if a+c == d:
                value = b
            assert value == kept
        assert reading == value
        hits += reading == h
    assert tables[0] == tables[1]
    return hits/16


def search(k):
    summary = {}
    seeds = [s for s in product(BITS, repeat=k) if not k or s[0] == 0]
    for colours in product(BITS, repeat=k):
        rates = [scan(colours, seed) for seed in seeds]
        key = "".join(map(str, colours)) or "empty"
        summary[key] = dict(minimum=min(rates), maximum=max(rates), optimal=rates.count(max(rates)))
    return dict(by_colour=summary, best=max(x["maximum"] for x in summary.values()),
                flights=16*len(seeds)*len(summary), flags=[])


def challenge(mode, delay=0, slot=None):
    blocks = 1 + (mode in ("repeat", "switch"))
    colours = (0, 1, 0, 1)*blocks
    tables = Counter(), Counter()
    retained = seen = second = first = count = 0
    for h, d, m, *masks in product(BITS, repeat=3+2*blocks):
        labels = (h,)*4
        if blocks == 2:
            labels += (h ^ (mode == "switch"),)*4
        left = tuple(masks[2*(i//4)+i%2] ^ ((i//2) % 2) for i in range(len(colours)))
        for key in (BITS if mode == "independent" else (d,)):
            right = encode(left, key, colours, labels)
            margins(tables, h, left, right, d, m)
            snapshots, reading = flight(colours, left, right, d, m, mode, delay, slot)
            retained += snapshots[-1] == labels[-1]
            seen += reading == labels[-1]
            changes = [int(x != y) for x, y in zip((m,)+snapshots, snapshots)]
            first += sum(changes[:4])
            second += sum(changes[4:])
            count += 1
    assert tables[0] == tables[1]
    return dict(flights=count, retained=retained/count, read=seen/count,
                first_changes=first/count, second_changes=second/count if blocks == 2 else None,
                flags=[])
