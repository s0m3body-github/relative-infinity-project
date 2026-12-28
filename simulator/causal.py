"""Finite circuits with pure local gates. Wires carry values, never scheduler state."""
from collections import deque
from dataclasses import dataclass
from itertools import combinations
from typing import Callable


@dataclass(frozen=True)
class Gate:
    inputs: tuple[str, ...]
    act: Callable

    def fire(self, wires):
        return self.act(*(wires[key] for key in self.inputs))


def serial(gates, order):
    wires = {}
    for key in order:
        if key in wires or key not in gates or not set(gates[key].inputs) <= wires.keys():
            raise ValueError("invalid serial order")
        wires[key] = gates[key].fire(wires)
    if wires.keys() != gates.keys():
        raise ValueError("incomplete order")
    return wires


def local(gates):
    """Fire upon completion of the input tuple. No chart or global counter."""
    wires, pending = {}, set()

    def deliver(key):
        if key in wires:
            return wires[key]
        if key in pending or key not in gates:
            raise ValueError("cycle or missing port")
        pending.add(key)
        gate = gates[key]
        value = gate.act(*(deliver(p) for p in gate.inputs))
        pending.remove(key)
        wires[key] = value
        return value

    for key in gates:
        deliver(key)
    return wires


def audit(gates, extra=None, markers=()):
    """Check all reachable cuts. Optional precedence edges constrain schedules only.

    Works for deterministic pure gates and immutable input values. Count histories
    without listing permutations. Track an optional first-writer latch separately.
    """
    extra = extra or {}
    need = {k: set(g.inputs).union(extra.get(k, ())) for k, g in gates.items()}
    if not extra.keys() <= gates.keys() or not set(markers) <= gates.keys():
        raise ValueError("unknown event")
    layer = {frozenset(): ({}, {None: 1})}
    cuts, edges, diamonds = 1, 0, 0
    for _ in gates:
        after = {}
        for cut, (wires, paths) in layer.items():
            ready = [k for k in gates if k not in cut and need[k] <= cut]
            if not ready:
                raise ValueError("blocked gate")
            for a, b in combinations(ready, 2):
                diamonds += 1
                if not need[b] <= cut | {a} or not need[a] <= cut | {b}:
                    raise AssertionError("disabled concurrent event")
            for k in ready:
                child = cut | {k}
                updated = {**wires, k: gates[k].fire(wires)}
                seen, counts = after.setdefault(child, (updated, {}))
                if seen != updated:
                    raise AssertionError(("different wire states", child))
                edges += 1
                for latch, n in paths.items():
                    tag = k if latch is None and k in markers else latch
                    counts[tag] = counts.get(tag, 0)+n
        cuts += len(after)
        layer = after
    wires, counts = layer[frozenset(gates)]
    return dict(cuts=cuts, edges=edges, diamonds=diamonds, extensions=sum(counts.values()),
                marked=counts if markers else {}, wires=wires)


def partition(read, transitions):
    """Greatest future equivalence for a finite deterministic experiment alphabet."""
    if any(t.keys() != read.keys() or not set(t.values()) <= read.keys()
           for t in transitions.values()):
        raise ValueError("an action must be defined and closed on every state")
    classes = read.copy()
    while True:
        groups = {}
        refined = {}
        for s in read:
            key = (classes[s], *(classes[t[s]] for t in transitions.values()))
            refined[s] = groups.setdefault(key, len(groups))
        if len(groups) == len(set(classes.values())):
            return refined
        classes = refined


def distinguish(pair, read, transitions):
    """Find a shortest distinguishing word when the finite partition separates."""
    queue, seen = deque([(pair, [])]), {pair}
    while queue:
        (s, t), path = queue.popleft()
        if read[s] != read[t]:
            return path
        for key, step in transitions.items():
            child = (step[s], step[t])
            if child not in seen:
                queue.append((child, path+[key]))
                seen.add(child)
    return None
