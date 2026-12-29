"""Traveling real reflection meter. Each gate is used once without its reference."""
from itertools import product,permutations
from math import cos,sin,pi,sqrt
import numpy as np
from .slot import I,P,BELL


def layers(n):
    if n%2==0:
        raise ValueError("use an odd number of positions")
    return np.array([((i+2)//2)*pi/(2*(n+1)) for i in range(n)])


def reflect(a):
    return np.array([[cos(2*a),sin(2*a)],[sin(2*a),-cos(2*a)]])


def fidelity(angles):
    return float(np.prod(np.cos(np.diff(np.r_[0.,angles])))**2)


def walk(angles):
    """Expand the actual histories. Test the final report against each true count."""
    states = np.array([[1.,0.]])
    weights = np.array([0])
    for a in angles:
        reflected = states@reflect(a)
        dot = np.sum(states*reflected,axis=1)
        states = np.vstack([states,reflected])
        weights = np.r_[weights,weights+1]
    b = len(angles)//2
    failure = sum(states[:,i]**2*(np.abs(weights-b-i)>b) for i in (0,1))
    mean = states.mean(axis=0)
    return dict(joint=float(mean@mean),failure=float(failure.max()),defect=float(np.ptp(dot)),
                words=len(weights))


def coherent(angles):
    """Explicit pre and post contacts on the signal, followed by Bell recovery."""
    n = len(angles)
    state = I[0]
    for _ in angles:
        state = np.kron(BELL,state)
    state = state.reshape((4,)*n+(2,))
    for j,a in enumerate(angles):
        # Equivalent to Z on the signal when the meter is in the negative mode.
        contact = np.zeros((4,2,4,2))
        for i in range(4):
            contact[i,:,i,:] = reflect(a) if i%2 else I
        op = contact.reshape(8,8)
        step = np.kron(np.kron(I,P.conj().T),I)@op@np.kron(np.kron(I,P),I)@op
        v = np.moveaxis(state,(j,-1),(0,1))
        v = np.tensordot(step.reshape(4,2,4,2),v,axes=2)
        state = np.moveaxis(v,(0,1),(j,-1))
    for _ in angles:
        state = np.tensordot(BELL,state,axes=1)
    return float(np.vdot(state,state).real)


def iterate(angles,retain):
    """Return all ideal pairs and misclassify the all-X input, respectively."""
    post = np.diag([1.,0.])
    end = post.copy()
    noise = np.array([[1.,retain],[retain,1.]])
    for a in angles:
        h = reflect(a)
        r = (I+h)/2
        post = (r@post@r.T)*noise
        end = (h@end@h.T)*noise
    return float(np.trace(post)),float(end[0,0])


def permute(n):
    seq = sorted(set(permutations(layers(n))))
    errs = []
    best = 0.
    for a in seq:
        angle = 0.
        for theta in a:
            angle = 2*theta-angle
        err = cos(angle)**2
        if err<1e-12:
            best = max(best,fidelity(a))
        errs.append(err)
    return dict(orders=len(seq),failures=sum(v>1e-12 for v in errs),
                worst=max(errs),best_valid=best)


def challenge(n):
    a = layers(n)
    ideal = fidelity(a)
    err = max(0.,ideal-cos(pi/(4*n))**(2*n))
    row = dict(n=n,ideal=ideal,outer=cos(pi/(4*n))**(2*n))
    if n<=17:
        full = walk(a)
        row["walk"] = full
        err = max(err,full["failure"],abs(full["joint"]-ideal))
    if n<=7:
        row["propagated"] = coherent(a)
        err = max(err,abs(row["propagated"]-ideal))
    if n<=9:
        row["orders"] = permute(n)
        err = max(err,abs(row["orders"]["best_valid"]-ideal))
    cases = []
    for r in (1.,.999,.99,.9,0.):
        joint,fail = iterate(a,r)
        cases.append([r,joint,fail])
        if r==1:
            err = max(err,abs(joint-ideal),abs(fail))
    # Adversarial error accumulating with alternating signs, and uniform tilt.
    tilt = pi/1800
    controls = []
    for mode in ("common","alternating","reverse"):
        actual = (a+tilt if mode=="common" else a+tilt*(-1.)**np.arange(n)
                  if mode=="alternating" else a[::-1])
        f,e = iterate(actual,1.)
        goal = 0. if mode=="reverse" else sin(2*tilt*(n if mode=="alternating" else 1))**2
        err = max(err,abs(e-goal),abs(f-fidelity(actual)))
        controls.append([mode,f,e])
    row.update(flags=[] if err<1e-9 else ["meter"],error=err,noise=cases,controls=controls)
    return row
