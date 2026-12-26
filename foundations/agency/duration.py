"""Sparse exact two-branch dynamics with local environment records.

All controlled Boolean gates permute the two populated basis vectors.
A fresh marker at each active gate rotates conditioned on the carrier.
Taking their inner products is exact for this input and interaction family.
"""
from math import sqrt
import numpy as np
from . import rule

B = 15/16
LAWS = ("external", "update", "contact", "use", "clean")
ROUTES = ("active", "bypass", "extra")


def program(distance, rounds, early, route):
    """Emit (position before, position after, control, target, contact role).

    Outer slots load/clear M at 0. Only moves or local CNOTs occur.
    """
    if distance < 1 or rounds < 1 or route not in ROUTES:
        raise ValueError("Invalid line or route")
    yield 0, 0, "A", "Y", "prepare"
    yield 0, 0, "C", "Y", "prepare"
    if not early:
        yield 0, 0, "A", "Y", "decode"
    for j in range(rounds):
        yield 0, 0, "Y", "M", "load"
        for run in range(2):
            for x in range(distance):
                yield x, x+1, "", "", "travel"
            yield distance, distance, "G", "M", "remote"
            for x in range(distance, 0, -1):
                yield x, x-1, "", "", "travel"
            if run == 0:
                if route == "extra":
                    for _ in range(2):
                        yield 0, 0, "M", "H", "scratch"
                if route == "bypass":
                    yield 0, 0, "Y", f"D{j}", "bypass"
                else:
                    yield 0, 0, "M", f"D{j}", "use"
                if early:
                    yield 0, 0, "A", f"D{j}", "align"
                else:
                    yield 0, 0, "", "", "idle"
        yield 0, 0, "Y", "M", "clear"
    if early:
        yield 0, 0, "A", "Y", "decode"


def overlap(role, law, s):
    if law not in LAWS or not (s > 0):
        raise ValueError("Unregistered process")
    if role in ("prepare", "decode", "load", "clear"):
        return 1.
    if law in ("external", "update"):
        return B**((s if law=="external" else 1)/8)
    if law=="contact" and role in ("scratch","use"):
        return B
    if law=="use" and role=="use":
        return B
    return 1.


def propagate(state, path, law, s):
    pos, fragments, exposed = 0, [], 0
    for start, stop, control, target, role in path:
        if start != pos or abs(stop-start)>1:
            raise ValueError("Nonlocal hop")
        if control and (start!=stop or (start!=0 and (control,target)!=("G","M"))):
            raise ValueError("Nonlocal read")
        if control:
            state[target] ^= state[control]
        v = overlap(role, law, s)
        if role not in ("prepare","decode","load","clear"):
            exposed += 1
        if v < 1.:
            fragments.append((v, sqrt(1-v*v)) if state["M"] else (1., 0.))
        pos = stop
    if pos != 0:
        raise ValueError("Lost message")
    return state, fragments, exposed


def trial(d, s, m, law, c, g, early, route="active"):
    if c not in (0,1) or g not in (0,1):
        raise ValueError("Unknown input")
    path = tuple(program(d, m, early, route))
    cols, bath = [], []
    for a in (0,1):
        state = dict(R=a, A=a, C=c, G=g, Y=0, M=0, H=0)
        state.update({f"D{j}":0 for j in range(m)})
        final, env, n = propagate(state, path, law, s)
        cols.append(final)
        bath.append(env)
    v = 1.
    for left,right in zip(*bath, strict=True):
        v *= left[0]*right[0]+left[1]*right[1]
    if any(cols[0][key]!=cols[1][key] for key in cols[0] if key not in ("R","A")):
        v = 0.
    # Projection on the returned pair and the learned record. Guard the reduction.
    if any(w["Y"]!=c or w["M"] or w["H"] or w["G"]!=g or w["C"]!=c or
           w["A"]!=a or w["R"]!=a for a,w in enumerate(cols)):
        raise ArithmeticError("Incorrect port or work")
    rho = np.zeros((8,8), complex)
    rho[np.ix_([c,6+c],[c,6+c])] = .5*np.array([[1,v],[v,1]])
    correct = sum(w[f"D{j}"]==(c^g) for w in cols for j in range(m))/(2*m)
    empty = [np.prod([z[0] for z in env]) for env in bath]
    return dict(F=rule.fidelity(rho, .5), correct=correct, game=rule.win(rule.records(rho), c),
                markers=len(bath[0]), full=float(((empty[0]+empty[1])/2)**2),
                exposed=n, steps=len(path)-3, time=len(path)*s)
