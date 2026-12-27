"""An internal Steane block per body, using the old pair gate on each rail."""
from itertools import combinations, product
from functools import reduce
from operator import xor
from math import cos, sin, pi
import numpy as np
from .. import channel as q

N = 128
IND = np.arange(N)
SYN = np.array([reduce(xor, (j+1 for j in range(7) if m >> j & 1), 0) for m in range(N)])
FIX = np.array([0]+[1 << j for j in range(7)])
ODD = np.array([m.bit_count() % 2 for m in range(N)])
SIGNS = 1-2*ODD


def spaces(n, k):
    """Unique reduced row echelon matrices with k independent binary rows."""
    for pivots in combinations(range(n), k):
        free = [(j, c) for j, i in enumerate(pivots) for c in range(i+1, n) if c not in pivots]
        for bits in range(1 << len(free)):
            rows = [1 << i for i in pivots]
            for t, (j, c) in enumerate(free):
                if bits >> t & 1:
                    rows[j] |= 1 << c
            yield rows


def enumerate_spaces(n):
    k = (n-1)//2
    count = orthogonal = valid = 0
    witness = None
    for rows in spaces(n, k):
        count += 1
        if any((x & y).bit_count() % 2 for x, y in product(rows, repeat=2)):
            continue
        orthogonal += 1
        span = {reduce(xor, (row for i, row in enumerate(rows) if mask >> i & 1), 0)
                for mask in range(1 << k)}
        # Products of two allowed errors must be detected or a stabilizer.
        errors = [0]+[1 << j for j in range(n)]
        accepted = all((x ^ y) in span or any(((x ^ y) & a).bit_count() % 2 for a in rows)
                       for x, y in combinations(errors, 2))
        if accepted:
            valid += 1
            witness = rows
    return dict(n=n, spaces=count, orthogonal=orthogonal, valid=valid, witness=witness)


def basis(positive=False):
    a = np.zeros((N, 2), complex)
    for k in range(8):
        mask = sum(1 << (j-1) for j in range(1, 8) if (k & j).bit_count() % 2)
        a[mask, 0] = 1/np.sqrt(8)
        a[127-mask, 1] = (1 if positive else -1)/np.sqrt(8)
    return a


def action(kind, error=0., phase=0.):
    if kind == "three":
        a = np.array([[1., (-1.)**i.bit_count()] for i in range(8)], complex)/np.sqrt(8)
        n = 3
    else:
        a, n = basis(kind == "positive"), 7
    enc = np.kron(a, a)
    k = np.arange(len(enc))
    out = enc.copy()
    # Independently apply the diagonal and then the two sets of rotations.
    for j in range(n):
        target = 1-j if kind == "misaligned" and j < 2 else j
        both = ((k >> j) & (k >> (target+n)) & 1).astype(bool)
        out[both] *= -np.exp(1j*phase)
    theta = pi/4+error/2
    for j in range(2*n):
        out = cos(theta)*out-1j*sin(theta)*out[k ^ (1 << j)]
    actual = enc.conj().T@out
    target = q.gate()
    amplitude = np.vdot(target, actual)/4
    defect = np.linalg.norm(out-amplitude*enc@target)
    return dict(kept=np.linalg.norm(actual)**2/4, overlap=abs(amplitude)**2,
                phase=[amplitude.real, amplitude.imag], defect=defect,
                isometry=np.linalg.norm(out.conj().T@out-np.eye(4)))


def hadamard(a):
    for j in range(7):
        a = (a[IND ^ (1 << j)]+a*(1-2*((IND >> j) & 1))[:, None, None])/np.sqrt(2)
    return a


def extract(a, phase=True, inverse=False, offset=0):
    """Columns are coherent local memory values. Last axis carries the input basis."""
    if phase:
        a = hadamard(a)
    k, m = IND[:, None], np.arange(a.shape[1])[None, :]
    def check(z):
        return z[k, m ^ SYN[:, None]]
    def correct(z):
        return z[k ^ FIX[m ^ offset], m]
    a = check(correct(a)) if inverse else correct(check(a))
    return hadamard(a) if phase else a


def transmit(x, z, full=False, offset=0):
    # Simultaneous test on an arbitrary superposition of both basis states.
    code = basis()
    input_state = code[IND ^ x]*SIGNS[(IND ^ x) & z][:, None]
    a = np.zeros((N, 8, 2), complex)
    a[:, 0] = input_state
    out = extract(a, offset=offset)
    undo = np.linalg.norm(extract(out, inverse=True, offset=offset)-a)
    if full:
        # With one Pauli input the first register has a definite value. Retain
        # it as a spectator while extracting the second into an independent blank.
        weights = np.linalg.norm(out, axis=(0, 2))**2/2
        k = int(np.argmax(weights))
        assert abs(weights[k]-1) < 1e-12
        a[:, 0] = out[:, k]
        out = extract(a, phase=False)
        undo = max(undo, np.linalg.norm(extract(out, phase=False, inverse=True)-a))
    block = np.einsum("ab,anc->nbc", code.conj(), out)
    p = np.linalg.norm(out, axis=(0, 2))**2/2
    traces = np.trace(block, axis1=1, axis2=2)
    return dict(bell=np.vdot(traces, traces).real/4, kept=np.linalg.norm(block)**2/2,
                record=int(np.argmax(p)), undo=undo, drift=abs(p.sum()-1))


def coherent(theta):
    # All seven rails see the same coherent Z rotation, with no error labels.
    code = basis()
    a = np.zeros((N, 8, 2), complex)
    a[:, 0] = code*np.exp(-.5j*theta*np.array([7-2*i.bit_count() for i in IND]))[:, None]
    out = extract(a)
    kraus = np.einsum("ab,anc->nbc", code.conj(), out)
    effect = np.einsum("nab,nac->nbc", kraus.conj(), kraus)
    coherence = np.vdot(kraus[:, 1, 1], kraus[:, 0, 0])
    weights = np.linalg.norm(kraus, axis=(1, 2))**2/2
    return dict(ell=[coherence.real, coherence.imag],
                bell=(1+coherence.real)/2, retained=np.trace(effect).real/2,
                record=weights.tolist(), error=max(np.linalg.norm(effect-q.I),
                np.linalg.norm(extract(out, inverse=True)-a),
                np.linalg.norm(kraus[:, 0, 1]), np.linalg.norm(kraus[:, 1, 0])))
