"""Reversible two-module world with an optional physical replacement on one leg."""
from functools import lru_cache
from math import cos, sin, sqrt, pi
import numpy as np

# Basis from most to least significant, one qubit per letter.
# Reference, action, environment, goal, reply, message, spare, decision,
# donor, donor partner, and forward marker.
WIRES = "RACGYMSDBPE"
MASK = {w: 1 << (len(WIRES)-i-1) for i, w in enumerate(WIRES)}
INDEX = np.arange(2**len(WIRES))
KINDS = ("goal", "relay", "oneway", "passive")
METHODS = ("swap", "mask", "phase", "minus")


@lru_cache(None)
def switch(a, b):
    return INDEX ^ ((INDEX & MASK[a] != 0)*MASK[b])


def link(x, a, b):
    return x[switch(a, b)]


def exchange(x, a, b):
    return link(link(link(x, a, b), b, a), a, b)


def prob(x, wire):
    return float(np.sum(abs(x[INDEX & MASK[wire] != 0])**2))


def source(c, g):
    if c not in (0, 1) or g not in (0, 1):
        raise ValueError("Bits required")
    x = np.zeros(len(INDEX), complex)
    for a in range(2):
        for b in range(2):
            x[c*MASK["C"] + g*MASK["G"] + a*(MASK["R"]+MASK["A"])
              + b*(MASK["B"]+MASK["P"])] = .5
    return x


def tag(x, angle):
    # Rotate marker E only on the occupied outgoing M rail.
    i = INDEX[(INDEX & (MASK["M"] | MASK["E"])) == MASK["M"]]
    y = x.copy()
    y[i] = cos(angle)*x[i] - sin(angle)*x[i+1]
    y[i+1] = sin(angle)*x[i] + cos(angle)*x[i+1]
    return y


def insert(x, method, inverse=False):
    if method == "swap":
        return exchange(x, "M", "B")
    if method not in METHODS:
        raise ValueError(method)
    z = {"mask": 1., "phase": 1j, "minus": -1.}[method]
    gate = np.where(INDEX & MASK["M"], z, 1.)
    return (gate.conj()*link(x, "B", "M") if inverse
            else link(gate*x, "B", "M"))


def route(x, kind, cut, method, inverse):
    levels = []
    def leg(state):
        return insert(state, method, inverse)
    def answer(state):
        if kind == "oneway" and not inverse:
            state = exchange(state, "M", "S")
        if kind in ("goal", "oneway"):
            state = link(state, "G", "M")
        if kind == "oneway" and inverse:
            state = exchange(state, "M", "S")
        return state
    for side in (("back", "out") if inverse else ("out", "back")):
        if (side == "back") != inverse:
            x = answer(x)
        if side == cut:
            x = leg(x)
        levels.append(prob(x, "M"))
    return x, levels


def decision(x, early, kind):
    if kind in ("passive", "oneway"):
        x = link(x, "Y", "D")
    if kind != "passive":
        x = link(x, "M", "D")
    return link(x, "A", "D") if early else x


def observe(x, levels):
    # R,A occupy the leading two axes. The rest are traced, including donor and partner.
    z = x.reshape(4, -1)
    pair = z @ z.conj().T
    f = (pair[0, 0]+pair[3, 3])/2+pair[3, 0].real
    # Bell projector on BP and blank MS. The detector and D are independent charges.
    i = INDEX[(INDEX & sum(MASK[t] for t in "MSBP")) == 0]
    blank = np.sum(abs(x[i]+x[i+MASK["B"]+MASK["P"]])**2)/2
    return {"rule": prob(x, "Y"), "decision": prob(x, "D"), "return": float(f.real),
            "blank": float(blank), "marker": prob(x, "E"), "wire": levels,
            "fringe": [float(2*pair[3, 0].real), float(2*pair[3, 0].imag)],
            "excursion": float(abs(np.vdot(x, x)-1))}


def trial(c, g, early, *, kind="goal", cut="none", method="swap", keep=True,
          mark="none", angle=pi/2):
    if kind not in KINDS or method not in METHODS or cut not in ("none","out","back"):
        raise ValueError((kind, method, cut))
    if mark not in ("none", "keep", "undo"):
        raise ValueError(mark)
    x = source(c, g)
    x = link(link(x, "A", "Y"), "C", "Y")
    if not early:
        x = link(x, "A", "Y")
    x = link(x, "Y", "M")
    if mark != "none":
        x = tag(x, angle)
    x, levels = route(x, kind, cut, method, False)
    x = decision(x, early, kind)
    if not keep:
        x = decision(x, early, kind)
    x, _ = route(x, kind, cut, method, True)
    if mark == "undo":
        x = tag(x, -angle)
    x = link(x, "Y", "M")
    if early:
        x = link(x, "A", "Y")
    return observe(x, levels)
