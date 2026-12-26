"""One reversible environment contact, optional loss and physical readouts.

Basis order is R,A,Y,C,E. The environment bit C is inaccessible after contact.
E is a blank marker. All output functions act on the reduced R,A,Y state.
"""
from itertools import product
from math import cos, pi, sin, sqrt
import numpy as np


def xor_gate(bits, control, target):
    i = np.arange(2**bits)
    return i ^ (((i >> (bits-1-control)) & 1) << (bits-1-target))


def evolve(p, q, c, mode="loss"):
    if not (0 <= p <= 1 and 0 <= q <= 1 and c in (0, 1)):
        raise ValueError("Invalid source or channel")
    if mode not in ("phase", "undo", "retain", "loss"):
        raise ValueError(mode)
    ket = np.zeros(32, complex)
    ket[2*c], ket[24+2*c] = sqrt(p), sqrt(1-p)
    for control in (1, 3):
        ket = ket[xor_gate(5, control, 2)]
    if mode in ("retain", "undo"):
        ket = ket[xor_gate(5, 2, 4)]
    if mode == "phase":
        ket[np.arange(32) & 8 != 0] *= 1j
    rho = np.outer(ket, ket.conj())
    # Project unread action with probability q during the contact.
    unlike = (np.bitwise_xor.outer(np.arange(32), np.arange(32)) & 8) != 0
    rho[unlike] *= 1-q
    if mode == "undo":
        mark = xor_gate(5, 2, 4)
        rho = rho[np.ix_(mark, mark)]
    decode = xor_gate(5, 1, 2)
    return np.trace(rho[np.ix_(decode, decode)].reshape(8, 4, 8, 4), axis1=1, axis2=3)


def pair(rho):
    return np.trace(rho.reshape(4, 2, 4, 2), axis1=1, axis2=3)


def replace(rho):
    # Swap the memory with a fair donor, tracing the exported original.
    return np.kron(pair(rho), np.eye(2)/2)


def memory(rho):
    return rho.diagonal().real.reshape(4, 2).sum(axis=0)


def fidelity(rho, p):
    psi = np.array([sqrt(p), 0., 0., sqrt(1-p)])
    return float((psi @ pair(rho) @ psi).real)


def fringe(rho):
    return 2*pair(rho)[3, 0]


def action(rho):
    # Joint diagonal of memory, two fair coin records, and a blank action.
    diagonal = np.kron(memory(rho), np.kron(np.full(4, .25), [1., 0.]))
    diagonal = diagonal[xor_gate(4, 0, 3)]
    i = np.arange(16)
    diagonal = diagonal[i ^ ((i & 6) == 6).astype(int)]
    return diagonal.reshape(8, 2).sum(axis=0)


def rotate(angle):
    u, v = cos(angle/2), sin(angle/2)
    return np.array([[u, v], [-v, u]])


def records(rho, tilt=pi/4):
    # P(first, second, memory | x, y), no access to the original C.
    out = np.zeros((2, 2, 2, 2, 2))
    controlled = xor_gate(3, 2, 1)
    for x, y in product(range(2), repeat=2):
        basis = np.kron(np.kron(rotate(x*pi/2), rotate((-1)**y*tilt)), np.eye(2))
        u = basis[controlled]
        out[x, y] = (u @ rho @ u.T).diagonal().real.reshape(2, 2, 2)
    return out


def win(table, c):
    return float(sum(table[x, y, a, a ^ (x & y) ^ c].sum()
                     for x, y, a in product(range(2), repeat=3))/4)


def local():
    # Allow even the first station to know c. A strategy has four answer bits per side.
    hist = [0]*9
    for bits in product(range(2), repeat=8):
        wins = sum((bits[2*c+x] ^ bits[4+2*c+y]) == ((x & y) ^ c)
                   for x, y, c in product(range(2), repeat=3))
        hist[wins] += 1
    # Deliberately break isolation. A common fair pad hides the message in the outputs.
    leaked = [(x, y, c, pad, pad ^ (x & y) ^ c)
              for x, y, c, pad in product(range(2), repeat=4)]
    message = sum((a ^ b) == ((x & y) ^ c) for x, y, c, a, b in leaked)/len(leaked)
    return dict(histogram=hist, best=max(i for i, count in enumerate(hist) if count)/8,
                message=message, flags=[])
