"""An external verifier for one repeated operation and a terminal binary query.

Input words specify answers at every valid stopping count, starting with zero.
A supplied calibration message chooses a start state once. The resulting machine
has no other input besides another operation or a request for the current bit.
No part of a physical world's dynamics consults this table.
"""
from bisect import bisect_left
from dataclasses import dataclass


@dataclass(frozen=True, slots=True)
class StopTable:
    starts: tuple[int, ...]
    successor: tuple[int, ...]
    output: str

    @property
    def state_bits(self):
        return (len(self.output)-1).bit_length()

    def sequence(self, state, length):
        """Audit a path. Only the state index persists in an online prediction."""
        if not 0 <= state < len(self.output) or length < 0:
            raise ValueError("invalid state or sequence length")
        bits = []
        for _ in range(length):
            bits.append(self.output[state])
            state = self.successor[state]
        return "".join(bits)


def compile_stops(words):
    """Minimum states for finite binary answer strings with known starts.

    Every remaining suffix is a demand on some reachable state. A pair can
    share one only if the shorter agrees with the longer up to its deadline.
    Distinct prefix-maximal demands therefore require distinct states. A
    transition to any maximal extension of the remaining demand suffices by
    induction. Construction materializes suffixes and can use quadratic space.
    """
    if isinstance(words, str):
        raise ValueError("supply a collection of answer strings")
    words = tuple(words)
    if not words or any(not isinstance(w,str) or not w or set(w)-set("01") for w in words):
        raise ValueError("nonempty binary answer strings required")
    demands = sorted({w[i:] for w in words for i in range(len(w))})
    # Any proper extensions come immediately after the prefix in sorted order.
    maximal = [w for i,w in enumerate(demands)
               if i+1 == len(demands) or not demands[i+1].startswith(w)]

    def extend(prefix):
        index = bisect_left(maximal, prefix)
        if index == len(maximal) or not maximal[index].startswith(prefix):
            raise AssertionError("uncovered demand")
        return index

    return StopTable(tuple(map(extend,words)),
                     tuple(extend(w[1:]) for w in maximal),
                     "".join(w[0] for w in maximal))
