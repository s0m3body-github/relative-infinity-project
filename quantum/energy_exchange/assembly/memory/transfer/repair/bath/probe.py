"""Direct amplitudes for a moving fifth spin, a detector, and an isolated reference."""
from functools import lru_cache
from math import cos, sin, pi
from fractions import Fraction as F
import numpy as np
from ... import channel as q
from . import motion as m

PLUS = (q.I+q.X)/2
MIXED = q.I/2
EYE = np.eye(32, dtype=complex)


@lru_cache(None)
def gate(i, j, turn, phase):
    if j == 4:
        v = cos(turn/2)*q.I-1j*sin(turn/2)*q.X
        u = q.tensor(q.I, v) @ np.diag([1., 1., 1., -np.exp(1j*phase)])
    else:
        u = q.gate()
    return q.place(u, (i, j), 5)


def flight(v, x, turn, phase):
    parts = [EYE]*12
    for t, i, j in m.encounters(v, x):
        k = int(t)
        parts[k] = gate(i, j, turn, phase) @ parts[k]
    return parts


def operator(parts):
    u = EYE
    for a in parts:
        u = a @ u
    return u


def bell(u, env=PLUS):
    # Contract the untouched Bell half. Spectators are completely mixed.
    k = (u[:16, :16]+u[16:, 16:])/2
    return float(np.trace(q.act(q.tensor(np.eye(8)/8, env), k)).real)


def reference(u, env=PLUS):
    initial = q.tensor(q.BELL, np.eye(8)/8, env)
    out = q.act(initial, q.tensor(q.I, u))
    return float(np.trace(q.BELL @ q.reduced(out, [0, 1])).real)


def read(parts, env=PLUS):
    u = operator(parts[1:])
    score = 0.
    for sign in (0, 1):
        packet = q.tensor((np.eye(16)+(-1)**sign*q.word("IXXX"))/16, env)
        body = q.reduced(q.act(packet, u), [0])
        score += q.detector(body)[sign]/2
    return bell(u @ parts[0], env), score


def copy(parts, cut, axis):
    # Copy to a fresh pointer without reading it. Tracing that pointer gives
    # (rho + P rho P)/2 on the carrier and its partners.
    a, b = operator(parts[:cut]), operator(parts[cut:])
    change = q.place(q.P[axis], [4], 5)
    return ((bell(b @ a)+bell(b @ change @ a))/2,
            (1+bell(a.conj().T @ change @ a))/2)


def inverse_error(parts):
    a = operator(parts)
    undo = operator([u.conj().T for u in reversed(parts)])
    return np.linalg.norm(undo @ a-EYE)


def interval(v, turn, phase, copies=False):
    cells = list(m.cells(v))
    mean, mixed = np.zeros(2), np.zeros(2)
    interventions = np.zeros((2, 11, 2))
    err = 0.
    for a, b, _, hits in cells:
        length = m.T*v.denominator
        x, weight = F(a+b, 2*length), (b-a)/length
        parts = flight(v, x, turn, phase)
        f, p = read(parts)
        fm, pm = read(parts, MIXED)
        mean += weight*np.array([f, p])
        mixed += weight*np.array([fm, pm])
        err = max(err, inverse_error(parts), abs(reference(operator(parts))-f))
        if copies:
            expect = 1. if m.silent(hits) else .5
            expect_p = 1.-(hits[3] % 2)/2
            err = max(err, abs(f-expect), abs(p-expect_p), abs(fm-f), abs(pm-p))
            for k, axis in enumerate("ZX"):
                for cut in range(1, 12):
                    after, backward = copy(parts, cut, axis)
                    interventions[k, cut-1] += weight*np.array([after, backward])
                    if k == 0:
                        err = max(err, abs(f-after), abs(1-backward))
    return dict(v=str(v), cells=len(cells), turn=turn, phase=phase, plus=mean.tolist(),
                mixed=mixed.tolist(), copies=interventions.tolist() if copies else None,
                error=err, flags=["sensor"] if err > 1e-10 else [])
