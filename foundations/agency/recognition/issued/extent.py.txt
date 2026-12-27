"""What reaches the sites themselves after contact formation?"""
from functools import lru_cache
import numpy as np
from . import ring

H = 32


def period(history, ticks):
    # Bits 0 to ticks are ordered by arrival, starting with the local launch.
    guess = np.full(history.shape, ticks+1)
    for d in range(ticks, 0, -1):
        agreement = ((history ^ (history >> d)) & ((1 << (ticks+1-d))-1)) == 0
        guess[agreement] = d
    return guess


def local(g, tag, ticks, counterfeit=False):
    """Only two local counts, the retained launch and a left stream reach readout.

    Zero on the wire is silence. One and two encode a carrier and its payload.
    """
    if not 1 <= ticks <= H:
        raise ValueError(ticks)
    outgoing = tag[:, :, None].astype(np.int64)+1
    counts = np.zeros_like(g, dtype=np.int64)
    listening = np.ones_like(g)
    first = np.zeros_like(tag)
    history = tag.astype(np.int64)
    for t in range(1, ticks+1):
        sent = np.where(g, outgoing, int(counterfeit))
        received = np.where(g, ring.mate(sent), 0)
        listening &= received != 0
        counts += listening
        first = np.where((first == 0) & (received[:, :, 0] == tag+1), t, first)
        history |= (received[:, :, 0] == 2).astype(np.int64) << t
        outgoing = received[:, :, ::-1]
    bounded = (~listening).all(axis=2)
    circulating = listening.all(axis=2)
    size = np.where(bounded, 1+counts.sum(axis=2), 0)
    if np.any(circulating):
        size[circulating] = period(history[circulating], ticks)
    return dict(size=size, first=first, history=history, bounded=bounded)


@lru_cache(None)
def primitive(n):
    return 2**n-sum(primitive(d) for d in range(1, n) if n % d == 0)


def rotating(n):
    words = np.arange(2**n)
    tags = (words[:, None] >> np.arange(n)) & 1
    g = np.ones((len(tags), n, 2), dtype=bool)
    result = local(g, tags, H)
    flags = []
    # Independent verifier reads the preparations. No site is given n.
    full = np.ones(len(tags), dtype=bool)
    for d in range(1, n):
        full &= (np.roll(tags, d, axis=1) != tags).any(axis=1)
    right = (result["size"] == n)
    if (full.sum() != primitive(n) or not np.all(right == full[:, None])
            or np.any(result["bounded"])):
        flags.append("period")
    first = result["first"] == n
    if first[:, 0].sum() != 2 or first.all(axis=1).any():
        flags.append("first")
    earlier = {}
    for h in (1, 4, 8, 16, 2*n, H):
        guess = period(result["history"], h)
        earlier[str(h)] = [int((guess == n).all(axis=1).sum()), int((guess == n).sum())]
        if h >= 2*n and np.any(guess != result["size"]):
            flags.append("horizon")
    # Keep k consecutive sites free, fix the rest at zero. Also substitute
    # a deterministic tape with the exact same initial bits.
    fixed = [int(right[:1 << k, 0].sum()) for k in range(n+1)]
    replay = local(g, tags.copy(), H)
    if any(not np.array_equal(result[k], replay[k]) for k in result):
        flags.append("replay")
    if not np.all(result["size"][0] == 1) or not np.all(result["size"][1] == n):
        flags.append("one mark")
    return dict(n=n, words=len(words), correct=int(full.sum()), first_one=int(first[:, 0].sum()),
                first_all=int(first.all(axis=1).sum()), fixed=fixed, horizon=earlier, flags=flags)


def restore(n, b, mode):
    # Reuse the independent lane order and every draw of the earlier experiment.
    rng = np.random.default_rng([27122026, n])
    size = ring.LANES, n, 2
    g = np.zeros(size, dtype=bool)
    for _ in range(16):
        proposals = rng.integers(0, 2, size, dtype=np.uint8).astype(bool)
        q = rng.integers(0, 16, size, dtype=np.uint8) % (1 << b)
        w = rng.integers(0, 16, size, dtype=np.uint8) % (1 << b)
        g = ring.update(g, proposals, q, w, mode)
    return g


def formed(n, b, mode, old):
    flags, stages = [], []
    g = restore(n, b, mode)
    if ring.measure(g) != old:
        flags.append("prior")
    rng = np.random.default_rng([27122026, n, 16])
    tag = rng.integers(0, 2, g.shape[:2], dtype=np.int64)
    reach = ring.pulse(g)
    pop = np.array([i.bit_count() for i in range(1 << n)])
    actual = pop[reach]
    cycle = ring.links(g).all(axis=1)
    clean = local(g, tag, H)
    if (np.any(clean["size"][~cycle] != actual[~cycle]) or not clean["bounded"][~cycle].all()
            or np.any(clean["bounded"][cycle])):
        flags.append("paths")
    for t in range(4):
        if t:
            q = rng.integers(0, 1 << b, g.shape, dtype=np.uint8)
            w = rng.integers(0, 1 << b, g.shape, dtype=np.uint8)
            g = ring.update(g, np.zeros_like(g), q, w, mode)
        if not np.array_equal(ring.pulse(g), reach):
            flags.append(["working links", t])
        check = local(g, tag, H, True)
        unilateral = (g & ~ring.mate(g)).any(axis=(1, 2))
        bad = check["size"] != actual
        if np.any((check["size"] != clean["size"])[~unilateral]):
            flags.append(["no fake", t])
        stages[str(t)] = dict(unilateral=int(unilateral.sum()), wrong_worlds=int(bad.any(axis=1).sum()),
                              wrong_sites=int(bad.sum()), undecided=int((check["size"] == 0).sum()))
    if mode == "copy" and stages["0"] != stages["3"]:
        flags.append("perfect copy")
    return dict(n=n, b=b, kind=mode, cycles=int(cycle.sum()), lanes=ring.LANES, flags=flags,
                clean_errors=int((clean["size"] != actual).sum()), challenges=stages)
