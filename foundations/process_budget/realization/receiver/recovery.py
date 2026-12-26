"""Position-resolved polar return under the supplied ensemble and a blank work space."""
import numpy as np
from . import manufacture as m, pointer


def send(matrix,data):
    # Compile a (possibly tall) map on local modes and physically apply the paired rotations.
    from types import SimpleNamespace
    phases,layers = m.mesh(matrix)
    chip = SimpleNamespace(phases=phases,layers=layers)
    raw = np.zeros((1,len(phases),data.shape[1]),complex)
    raw[0,:len(matrix.T)] = data
    z = pointer.mix(raw,chip)[0]
    return z,len(layers)+1,sum(len(i) for i,a,b in layers)


def recover(x,blocks):
    """x carries the sqrt prior in its columns. Blocks map to disjoint position sectors."""
    n = len(x)
    rho = x@x.conj().T
    if (abs(np.trace(rho)-1)>1e-10 or
            np.linalg.norm(sum(b.conj().T@b for b in blocks)-np.eye(n))>1e-9):
        raise ValueError("Non-normalized ensemble or position law")
    weights = np.sum(abs(x)**2,axis=0)
    if min(weights)<=0:
        raise ValueError("Zero weight")
    best,inverse,score,average,number,depth,gates,alignment = 0.,0.,0.,0.,0.,0,0,0.
    retained = []
    for b in blocks:
        if len(b)>n:
            raise ValueError("Return needs a larger ancilla")
        u,s,vh = np.linalg.svd(b@rho,full_matrices=False)
        transfer = vh.conj().T@u.conj().T
        before = b@x
        out,steps,rotations = send(transfer,before)
        ip = np.sum(x.conj()*out,axis=0)
        best += s.sum()**2
        score += abs(ip.sum())**2
        average += (abs(ip)**2/weights).sum()
        outcome = np.linalg.norm(before)**2
        retained.append(float(outcome))
        inverse += outcome**2
        number += np.linalg.norm(out)**2
        depth = max(depth,steps)
        gates += rotations
        alignment = max(alignment,np.linalg.norm(transfer@before-out))
    if abs(score-best)>1e-9 or abs(number-1)>1e-9 or inverse>best+1e-9 or alignment>1e-9:
        raise ArithmeticError("Recovery mismatch")
    return dict(best=float(best),compiled=float(score),inverse=float(inverse),average=float(average),
                blank=float(number),error=float(alignment),probability=retained,
                polar_depth=depth,polar_pairs=gates)
