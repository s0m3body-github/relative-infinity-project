"""Check the whole reversible extension, including the return on a changed input."""
from functools import lru_cache
from math import sqrt
import numpy as np


def unitary(h):
    if not abs(h) <= 1:
        raise ValueError("Outside complex disk")
    # Column order MBP. Prepare a Bell pair on BP and swap M,B.
    u = np.zeros((8, 8), complex)
    for i in range(8):
        m, b, p = i//4, (i//2)%2, i%2
        for t in (0, 1):
            u[4*t+2*m+(p^t), i] = (-1)**(t*b)/sqrt(2)
    w = np.eye(8, dtype=complex)
    s = sqrt(1-abs(h)**2)
    w[np.ix_([6,1],[6,1])] = [[h.conjugate(), -s], [s, h]]
    return u @ w.conj().T


def channel_error(u):
    v = u[:, [0,4]]
    worst = np.max(abs(u.conj().T@u-np.eye(8)))
    # Includes off-diagonal matrix units. The check covers reference extensions.
    probes = [np.eye(4)[i].reshape(2,2) for i in range(4)]
    for z in (1., -1., 1j, -1j):
        probes.append(np.outer([1,z],[1,z.conjugate()])/2)
    for q in probes:
        out = np.trace((v@q@v.conj().T).reshape(2,4,2,4), axis1=1, axis2=3)
        worst = max(worst, np.max(abs(out-np.eye(2)*np.trace(q)/2)))
    return float(worst)


def overlap(u, c):
    z = np.diag([1]*4+[-1]*4)
    k = u.conj().T @ z @ u
    x = np.arange(8)^4
    a, b = k[:,0], k[x,4]
    return np.vdot(b,a) if not c else np.vdot(a,b)


@lru_cache(None)
def permutation(control, target):
    # Leading axes RACGYD, then MBP. Explicit permutations of the full basis.
    i = np.arange(512)
    cm, tm = (256 >> "RACGYDMBP".index(w) for w in (control, target))
    return i ^ ((i & cm != 0)*tm)


def perform(u, p, c, g, early, keep=True, *, inverse=None, phase=False):
    """Pure state, including donor purification. 'phase' adds Z for dephasing pairs."""
    if not (0 < p < 1 and c in (0,1) and g in (0,1)):
        raise ValueError("Invalid preparation")
    z = np.zeros(512, complex)
    i = 64*c+32*g
    z[i], z[384+i] = sqrt(p), sqrt(1-p)
    for control in "AC" if early else "ACA":
        z = z[permutation(control,"Y")]
    z = z[permutation("Y","M")]
    z = (z.reshape(-1,8) @ u.T).ravel()
    z = z[permutation("G","M")]
    if phase:
        z[np.arange(512)&128 != 0] *= -1
    for _ in range(1 if keep else 2):
        for control in "MA" if early else "M":
            z = z[permutation(control,"D")]
    z = z[permutation("G","M")]
    z = (z.reshape(-1,8) @ (u if inverse is None else inverse).conjugate()).ravel()
    z = z[permutation("Y","M")]
    if early:
        z = z[permutation("A","Y")]
    vec = z.reshape(4,16,8)
    proj = sqrt(p)*vec[0]+sqrt(1-p)*vec[3]
    fringe = np.vdot(vec[3], vec[0])/sqrt(p*(1-p))
    def weight(x):
        return float(np.vdot(x,x).real)
    return dict(F=weight(proj), joint=weight(proj[:,0]), blank=weight(vec[:,:,0]),
                fringe=[float(fringe.real), float(fringe.imag)],
                rule=weight(z[np.arange(512)&16 != 0]),
                decision=weight(z[np.arange(512)&8 != 0]), norm=weight(z))
