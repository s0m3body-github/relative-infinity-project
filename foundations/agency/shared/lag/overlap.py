"""Direct physical transcript histograms and matched independent controls."""
from collections import Counter
from itertools import product
from .delay import run
from .ports import aligned

FRAME = (0,1,0,1,2,0,2,1,2,2)


def universal(bound):
    blank = (0,)*bound
    return blank+(1,)+blank+(2,)+blank


def histograms(inputs,d):
    output = []
    for gate in aligned():
        hist = Counter()
        for tape in range(1<<(len(inputs)+d)):
            record,_ = run(gate,inputs,d,tape)
            hist[tuple(record)] += 1
        if set(hist.values())!={1}:
            raise ArithmeticError("unexpected path multiplicity")
        output.append(hist)
    return output


def disconnected(gate):
    # No copy at all. The matched second input has its own independent tape.
    for inputs in product(range(4),repeat=3):
        frames = Counter(tuple(gate[x]^noise for x,noise in zip(inputs,word))
                         for word in product(range(4),repeat=3))
        if len(frames)!=64 or set(frames.values())!={1}:
            raise ArithmeticError("independent control")
