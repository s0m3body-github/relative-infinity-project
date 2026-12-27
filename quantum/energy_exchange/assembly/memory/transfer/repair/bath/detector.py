"""Independently integrate two moving carriers. Only correlate the final local records."""
from fractions import Fraction as F
import json
from pathlib import Path
from math import floor, pi, log, ceil
from functools import lru_cache
import numpy as np
from ... import handoff as h, channel as q
from . import pair as p

D = Path(__file__).parent
EDGES, TIMES = h.route(laps=4)
BITS = (np.arange(16)[:, None] >> np.arange(3, -1, -1)) & 1
SPEEDS = {43: (F(3, 4), F(1)), 18: (F(-1, 2), F(-1, 4)), 34: (F(0), F(1))}


def histogram(key):
    row = json.loads((D/"pair.json").read_text())["results"]["pair"+str(key)]
    assert (F(row["v"]), F(row["w"])) == SPEEDS[key]
    return sum(float(F(v))*p.state(*map(int, k)) for k, v in row["hist"].items())


def measure(rho):
    probs, means = [], []
    blank = (q.I+q.Z)/2
    for setting in ("XZ", "ZX", "YY"):
        joint = q.tensor(rho, blank, blank)
        for i, letter in enumerate(setting):
            op = q.P[letter]
            u = (q.tensor(q.I+op, q.I)+q.tensor(q.I-op, q.X))/2
            joint = q.act(joint, q.place(u, (i, i+2), 4))
        out = q.reduced(joint, [2, 3]).diagonal().real
        assert abs(out.sum()-1.) < 1e-10 and min(out) > -1e-10
        means.append(float(out @ [1, -1, -1, 1]))
        probs.append(out.tolist())
    return dict(means=means, total=sum(means), probs=probs)


def fade(rho, a, b):
    # Independently reduce the initial transverse polarization of each carrier.
    return rho*q.tensor([[1., a], [a, 1.]], [[1., b], [b, 1.]])


@lru_cache(None)
def layers(v):
    # Generate a new partition from all body contact times over four laps.
    # No reduction to Pauli errors, no access to the first partition.
    meetings = []
    cuts = {F(0), F(1)}
    for i, (start, speed) in enumerate(zip(h.POSITIONS, h.SPEEDS)):
        z = start
        for j, t in enumerate([*TIMES, F(4)]):
            if j < len(EDGES) and i not in EDGES[j]:
                continue
            y = start+(speed-v)*t
            cuts.update((z % 1, y % 1))
            meetings.append((j, i, min(z, y), max(z, y)))
            z = y
    points = sorted(cuts)
    weights = np.array([float(b-a) for a, b in zip(points, points[1:])])
    array = np.zeros((len(weights), 53, 4), int)
    for k, (a, b) in enumerate(zip(points, points[1:])):
        x = (a+b)/2
        for j, i, lo, hi in meetings:
            array[k, j, i] = floor(hi-x)-floor(lo-x)
    count = int(12*sum(abs(speed-v) for speed in h.SPEEDS))
    assert np.all(3*array.sum(axis=(1, 2)) == count)
    return weights, array @ BITS.T, count


def integrate(key, phase, turn):
    ax, bx = SPEEDS[key]
    dx, x, nx = layers(ax)
    dy, y, ny = layers(bx)
    u = [q.place(q.gate(turn, 0.), e, 4) for e in EDGES]
    A, B = (np.exp(1j*(pi+phase)*t) for t in (x, y))
    rho = np.zeros((4, 4), complex)
    full = local = 0.
    err = 0.
    eye = np.eye(16, dtype=complex)
    for k, wa in enumerate(dx):
        # Four occupation branches for every rectangle in this strip.
        ops = np.broadcast_to(eye, (len(dy), 4, 16, 16)).copy()
        for j in range(53):
            ops[:, 2:] *= A[k, j, :, None]
            ops[:, 1::2] *= B[:, j, None, :, None]
            if j < 52:
                ops = u[j] @ ops
        ops = ops @ ops @ ops
        adj = ops.conj().swapaxes(-1, -2)
        err = max(err, float(np.max(np.abs(adj @ ops-eye))))
        flat = ops.reshape(len(dy), 4, 256)
        weights = wa*dy
        rho += np.einsum("k,kai,kbi->ab", weights, flat, flat.conj())/64
        traces = np.trace(ops, axis1=-1, axis2=-2)
        full += float(weights @ (np.abs(traces)**2).sum(axis=1))/(4*256)
        partial = ops[:, :, :8, :8]+ops[:, :, 8:, 8:]
        local += float(weights @ (np.abs(partial)**2).sum(axis=(1, 2, 3)))/(4*32)
    if phase == turn == 0.:
        err = max(err, np.linalg.norm(rho-histogram(key)), abs(1-full), abs(1-local))
    comp = np.exp(-.5j*phase*np.array([0, ny, nx, nx+ny]))
    corrected = rho*np.outer(comp, comp.conj())
    return dict(key=key, phase=phase, turn=turn, contacts=[nx, ny],
                rectangles=len(dx)*len(dy), raw=measure(rho), calibrated=measure(corrected),
                return_all=full, return_zero=local, negativity=p.negativity(rho), error=err,
                flags=["detector"] if err > 1e-10 else [])


def preparation(key):
    rho = histogram(key)
    grid = {str(t): measure(fade(rho, t, t))["total"] for t in (0., .5, .8, .9, .95, .99, 1.)}
    target = grid["1.0"]
    # Independent random setting. One-sided Hoeffding at the midpoint,
    # for each of the false alarm and false miss risks under the specified model.
    count = ceil(18*log(100.)/((target-1)/2)**2) if target > 1+1e-10 else None
    return dict(grid=grid, one=measure(fade(rho, 0., 1.)), count=count, flags=[])
