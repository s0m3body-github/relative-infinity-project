"""Conditional states of the three working spins of one corrected block."""
from math import cos, sin, sqrt
from functools import reduce
from operator import xor
import numpy as np
from quantum.energy_exchange.assembly.memory.transfer import channel as q
from quantum.energy_exchange.assembly.memory.transfer.repair import block as b


def sum_masks(angles):
    out = np.zeros((8,2),complex)
    for mask in range(128):
        indices = [j+1 for j in range(7) if mask>>j&1]
        address = reduce(xor,indices,0)
        amp = 1.+0j
        for j,t in enumerate(angles):
            amp *= -1j*sin(t/2) if mask>>j&1 else cos(t/2)
        out[address] += amp*np.array([1,(-1)**(len(indices)+int(address!=0))])
    return out


def physical(angles):
    code = b.basis()
    inp = np.zeros((128,8,2),complex)
    inp[:,0] = code
    phase = np.ones(128,complex)
    for j,t in enumerate(angles):
        phase *= np.exp(-.5j*t*(1-2*(b.IND>>j&1)))
    out = b.extract(inp*phase[:,None,None])
    components = np.einsum("ab,anc->nbc",code.conj(),out)
    records = components[:,(0,1),(0,1)]
    residue = np.linalg.norm(out-code[:,None,:]*records[None,:,:])
    rev = b.extract(out,inverse=True)*phase.conj()[:,None,None]
    return records,float(max(residue,np.linalg.norm(rev-inp)))


def distance(diff):
    return float(abs(np.linalg.eigvalsh(diff)).sum()/2)


def analyse(angles):
    a,err = physical(angles)
    err = max(err,float(np.linalg.norm(a-sum_masks(angles))))
    diff = a@q.Z@a.conj().T
    ell = np.vdot(a[:,1],a[:,0])
    d = distance(diff)
    tv = float(sum(abs(diff.diagonal()))/2)
    bits = [distance(q.reduced(diff,[2-i])) for i in range(3)]
    ideal = np.zeros((8,8))
    ideal[0,1:] = ideal[1:,0] = -1/sqrt(7)
    return dict(error=float(max(err,tv,abs(1-d*d-abs(ell)**2))),tv=tv,distance=d,bits=bits,
                ell=[float(ell.real),float(ell.imag)],uniform=float(np.trace(diff@ideal).real/2),
                p=(abs(a[:,0])**2).tolist())


def two(i,j,t):
    angles = [0.]*7
    angles[i-1],angles[j-1] = np.pi,t
    row = analyse(angles)
    rec,_ = physical(angles)
    # Addresses i and i XOR j survive. Compare the complete measured instrument
    # (data and address jointly), using a Bell input to test both coherences.
    pure = np.zeros((4,8),complex)
    pure[0],pure[3] = rec[:,0]/sqrt(2),rec[:,1]/sqrt(2)
    flipped = q.act(q.BELL,q.tensor(q.I,q.Z))
    witness = 0.
    for s in range(8):
        classical = np.zeros((4,4))
        if s==i:
            classical = cos(t/2)**2*q.BELL
        if s==i^j:
            classical = sin(t/2)**2*flipped
        witness = max(witness,np.linalg.norm(np.outer(pure[:,s],pure[:,s].conj())-classical))
    coupled = pure.reshape(-1)
    rho = np.outer(coupled,coupled.conj())
    # Copy to a third, inaccessible memory by a reversible permutation.
    written = np.zeros((4,8,8),complex)
    written[:,range(8),range(8)] = pure
    reduced = written.reshape(32,8)@written.reshape(32,8).conj().T
    blocks = rho.reshape(4,8,4,8)*np.eye(8)[None,:,None,:]
    label_error = np.linalg.norm(blocks.reshape(32,32)-reduced)
    # Direct interference between the two addresses in their ordered basis.
    read = np.zeros((8,8),complex)
    read[np.ix_([i,i^j],[i,i^j])] = -q.Y
    measured = float(np.trace(read@rec@q.Z@rec.conj().T).real/2)
    err = max(row["error"],witness,label_error,abs(row["distance"]-abs(sin(t))),
              abs(measured-sin(t)),abs(row["ell"][0]-cos(t)),abs(row["ell"][1]),
              *(abs(x-(abs(sin(t)) if j==(1<<k) else 0)) for k,x in enumerate(row["bits"])))
    return dict(flags=[] if err<1e-10 else ["pair"],error=float(err),distance=row["distance"],
                signed=measured,bits=row["bits"],bell=float(np.trace(q.BELL@q.reduced(rho,[0,1])).real),
                visible_residue=float(max(label_error,witness)))
