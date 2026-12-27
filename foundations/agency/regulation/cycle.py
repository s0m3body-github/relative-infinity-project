"""What reaches another cell, and can it alter a later susceptibility back here?"""
from itertools import permutations
from ..boundaries import contacts as old

MODES = ("error", "incoming", "fixed")
PAIRS = tuple(permutations(range(4), 2))
ZERO = (0,)*4
# Each 128-bit block is one ordered pair, eight treatments, 16 initial words.
FULL = (1 << (128*len(PAIRS)))-1
INITIAL = tuple(v*(FULL//old.ONES) for v in old.INPUT)


def treatments():
    pulses = [[0]*4 for _ in range(3)]
    for k, (i, j) in enumerate(PAIRS):
        for trial in range(8):
            for slot, pos in enumerate((i, j, i)):
                if trial >> slot & 1:
                    pulses[slot][pos] |= old.ONES << (128*k+16*trial)
    return pulses


PROBES = treatments()


def simulate(right, left, h, mode, initial=old.INPUT, full=old.ONES, pulses=None):
    if mode not in MODES or not 1 <= h <= 6:
        raise ValueError(mode)
    # Actions are recorded after cancelling the known local challenge.
    # The next gate uses the committed response and the returned bit.
    m = initial
    gate = (full,)*4
    records = []
    for t in range(2*h+1):
        signal = pulses[t//h] if pulses is not None and t % h == 0 else ZERO
        a = tuple(x ^ (z & g) for x, z, g in zip(m, signal, gate))
        records.append(a)
        if t == 2*h:
            break
        slot = t % h
        m = (a[1], a[0] ^ (a[2] if left >> slot & 1 else 0),
             a[3] ^ (a[1] if right >> slot & 1 else 0), a[2])
        if mode == "error":
            gate = tuple(x ^ y for x, y in zip(a, m))
        elif mode == "incoming":
            gate = m
    return tuple(records)


def observed(right, left, h, mode):
    final = simulate(right, left, h, mode, INITIAL, FULL, PROBES)[-1]
    result = []
    for k, (i, _) in enumerate(PAIRS):
        readings = final[i] >> (128*k)
        effect = 0
        for trial in range(8):
            effect ^= (readings >> (16*trial)) & old.ONES
        if effect not in (0, old.ONES):
            raise ValueError("context dependent return")
        result.append(int(bool(effect)))
    return tuple(result)


def scalar(right, left, h, mode):
    # Independent one-bit propagation per treatment without packed worlds.
    result = []
    for i, j in PAIRS:
        effect = 0
        for k in range(8):
            a = [int(site == i and k & 1) for site in range(4)]
            for t in range(2*h):
                b = [a[1], a[0], a[3], a[2]]
                if (right >> (t % h)) & 1:
                    b[2] ^= a[1]
                if (left >> (t % h)) & 1:
                    b[1] ^= a[2]
                if (t+1) % h == 0:
                    site = j if t+1 == h else i
                    gate = {"error": a[site] ^ b[site], "incoming": b[site], "fixed": 1}[mode]
                    b[site] ^= gate & (k >> ((t+1)//h))
                a = b
            effect ^= a[i]
        result.append(effect)
    return tuple(result)


def labels(partitions):
    parts = max(partitions, key=len)
    return "".join(str(next(j for j, p in enumerate(parts, 1) if p >> i & 1)) for i in range(4))


def compare(right, left, h):
    record = old.run(right, left, 1)
    if any(simulate(right, left, h, m)[:h+1] != record[:h+1] for m in MODES):
        raise ValueError("changed baseline")
    if any(old.direct(v) != old.infer(v) for v in record[:h+1]):
        raise ValueError("preparation check")
    result = dict(snapshot=labels(old.direct(record[h])), transcript=labels(old.history(record[:h+1])))
    before, last = map(old.supports, record[h-1:h+1])
    for mode in MODES:
        gate = {"error": tuple(v ^ w for v, w in zip(before, last)),
                "fixed": ZERO, "incoming": last}[mode]
        expected = tuple((gate[j] >> i) & (gate[i] >> j) & 1 for i, j in PAIRS)
        measured = observed(right, left, h, mode)
        if measured != expected:
            raise ValueError("return law")
        graph = [0]*4
        for x, (i, j) in zip(measured, PAIRS):
            graph[j] |= x << i
        result[mode] = labels(old.compatible(tuple(graph)))
        result[mode+"_pairs"] = sum(x << i for i, x in enumerate(measured))
    return result


def group(right):
    flags, cases = [], []
    for left in range(64):
        for h in range(1, 7):
            result = compare(right, left, h)
            for m in MODES:
                if left in (0, 63):
                    mask = sum(x << i for i, x in enumerate(scalar(right, left, h, m)))
                    if mask != result[m+"_pairs"]:
                        flags.append([m, h, left, "scalar"])
                # A cross-pair loop cannot run on one-way traffic.
                if (right == 0 or left == 0) and set(result[m][:2]) & set(result[m][2:]):
                    flags.append([m, h, left, "one-way"])
            cases.append([result[k] for k in ("snapshot", "transcript", *MODES,
                                                "error_pairs", "incoming_pairs")])
    return dict(flags=flags, right=right, cases=cases)
