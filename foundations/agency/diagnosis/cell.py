"""One record across a clocked cell. Offline synthesis, then replay on local letters."""
from bisect import bisect_right
from itertools import combinations_with_replacement, product
from math import prod

from .continuation import observations
from .limit import depth, separating
from .rates import LETTERS


def compile_clock(code):
    labels = code
    sizes = [len(set(labels.values()))]
    table = []
    for t in reversed(range(4)):
        previous, rows = {}, {}
        for prefix in product(LETTERS, repeat=t):
            key = "".join(prefix)
            row = tuple(labels[key+s] for s in LETTERS)
            previous[key] = rows.setdefault(row, len(rows))
        table.insert(0, list(rows))
        sizes.insert(0, len(rows))
        labels = previous
    return table, sizes


def read(table, word):
    cell = 0
    for level, sensor in zip(table, word):
        cell = level[cell][LETTERS.index(sensor)]
    return cell


def extend(example, certs):
    """Meet at a split of three plus four or four plus four further records."""
    ordered = sorted(example)
    def possibilities(n):
        return {prod(v): tuple(example[r] for r in v)
                for v in combinations_with_replacement(ordered, n)}
    triples, quads = possibilities(3), possibilities(4)
    right = sorted(quads)
    start = certs[-1]
    for depth_index, prefix in ((7, triples), (8, quads)):
        starts, tails = [0], []
        proven = dict(zip(zip(start["starts"], start["starts"][1:]), start["tails"]))
        for j in range(1, len(ordered)):
            i = starts[-1]
            tail = proven.get((i, j))
            if tail is None:
                pair = separating(ordered[i], ordered[j], prefix, right)
                if pair:
                    tail = prefix[pair[0]]+quads[pair[1]]
            if tail is not None:
                starts.append(j)
                tails.append(tail)
        start = dict(starts=starts, tails=tails)
        certs.append(start)
        if len(starts) == len(ordered):
            return


def build(world, issued, weak=False, save=False):
    raw = observations(world)
    ratios = {word: y/x for word, (x, y) in raw.items()}
    example = {r: name for name, r in ratios.items()}
    ordered = sorted(example)
    counts, records = depth(example)
    if counts != issued:
        raise ArithmeticError("earlier count")
    if weak and counts[-1] < len(ordered):
        extend(example, records)
    codes = []
    indices = {r: i for i, r in enumerate(ordered)}
    for t, record in enumerate(records):
        starts = record["starts"]
        if t == 0:
            mapping = {word: word.count("D") % 2 for word in raw}
        else:
            mapping = {word: bisect_right(starts, indices[r])-1 for word, r in ratios.items()}
        table, sizes = compile_clock(mapping)
        for word, label in mapping.items():
            if label != read(table, word):
                raise ArithmeticError("record")
        for i, seq in enumerate(record["tails"]):
            q = prod(ratios[v] for v in seq)
            if len(seq) > t or not ordered[starts[i]]*q < 1 < ordered[starts[i+1]]*q:
                raise ArithmeticError("lower bound")
        if sizes[-1] != len(starts) or max(sizes[:4]) > 28:
            raise ArithmeticError("storage")
        entry = dict(states=sizes, lower=(len(starts)-1).bit_length(),
                     upper=(max(sizes)-1).bit_length(), entries=sum(sizes[:4])*4)
        if save:
            entry["table"] = table
        if t > 6:
            entry["witnesses"] = record
        codes.append(entry)
    return dict(flags=[], codes=codes, covered=len(ordered) == codes[-1]["states"][-1])
