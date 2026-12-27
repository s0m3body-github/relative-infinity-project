"""Two control spins coupled by reversible contacts to the same or separate marks."""
from itertools import product
from math import sqrt
import numpy as np
from ..circulation import game, flight

H = (game.X+game.Z)/sqrt(2)
I = game.I
Z = game.Z
CZ = np.diag([1.,1.,1.,-1.])
LABELS = tuple(product((0,1),repeat=2))


def gram(f,hit):
    # Physical mark initially pure. One or both controls pass it.
    blank = np.sqrt([(1+f)/2,(1-f)/2])
    waves = []
    for u,v in LABELS:
        mark = blank
        if u and hit[0]:
            mark = Z@mark
        if v and hit[1]:
            mark = Z@mark
        waves.append(mark)
    return np.array(waves)@np.array(waves).T


def stream(f,d,shared,mode):
    # Full control density matrix, appending one fresh LR pair at each turn.
    # Trace the outgoing marks but leave both controls quantum until the end.
    assert 0<=shared<=d
    loss = gram(f,(1,1))**shared
    loss *= (gram(f,(1,0))*gram(f,(0,1)))**(d-shared)
    if mode=="tape":
        # Independent prewritten phase bits per mark with the same prior.
        law = np.array([1.,0.,0.,0.])
        for shift in [3]*shared+[1,2]*(d-shared):
            law = ((1+f)*law+(1-f)*law[np.arange(4)^shift])/2
        loss = sum(w*np.outer(s,s) for w,s in zip(law,2*np.kron(H,H)))
    if mode=="copy":
        # Record one control separately after any shared contacts.
        loss *= gram(0.,(1,0))
    if mode=="echo":
        loss = np.ones_like(loss)
    mask = np.ones((4,4))/4
    rho = mask
    phi = np.array([1.,0.,0.,1.])/sqrt(2)
    fresh = np.eye(4)/4 if mode=="renewal" else np.outer(phi,phi)
    gates = []
    for u,v in LABELS:
        x,z = game.X if u else I, Z if v else I
        gates.append(np.kron(z@x if mode=="reverse" else x@z,I))
    for j in range(3):
        size = len(rho)//4
        blocks = rho.reshape(4,size,4,size)
        out = np.empty((4,size*4,4,size*4))
        for a,b in product(range(4),repeat=2):
            out[a,:,b,:] = np.kron(blocks[a,:,b,:],gates[a]@fresh@gates[b].T)
        if j==2:
            return np.trace(out,axis1=0,axis2=2)
        out *= loss[:,None,:,None]
        step = np.kron(H,H)
        rho = np.einsum("ia,axby,jb->ixjy",step,out,step,optimize=True)
        rho = rho.reshape(16*size,16*size)


def read(state):
    # CNOT R -> L, then H on R, for each flight. Route 1,2 to the players.
    # XZ and ZX on the first two v spins become Z readings via CZ and H.
    gate = np.kron(I,H)@np.eye(4)[[0,3,2,1]]
    decoder = np.kron(np.kron(gate,gate),gate)
    order = np.arange(64).reshape((2,)*6).transpose(0,2,4,5,1,3).ravel()
    readout = np.kron(np.eye(16),np.kron(H,H)@CZ)@decoder[order]
    emitted = readout@state@readout.T
    result = {}
    for z,w,a,b in product(range(2),repeat=4):
        # z,w terminate the two paths. The current convention absorbs w into b.
        start = z*8+w*4+a*2+(b^w)
        block = emitted[start::16,start::16]
        correction = np.kron(I,Z if z else I)
        result[z,w,a,b] = correction@block@correction
    return result


def retain(cells,first,second):
    pair = np.zeros((4,4))
    for (_,_,a,b),block in cells.items():
        fix = np.kron(Z if first and a else I,Z if second and b else I)
        pair += fix@block@fix
    return pair


def expected(first,second,weight=1.):
    return (weight*np.eye(4)+first*np.kron(game.X,Z)+second*np.kron(Z,game.X)+
            (first*second/weight if weight else 0)*np.kron(game.Y,game.Y)).real/4


def trial(f,d,shared,mode="live"):
    out = stream(f,d,shared,mode)
    basis = flight.axes(3)
    cells = read(out)
    lam,c = f**d,f**(2*(d-shared))
    if mode=="echo":
        lam = c = 1.
    error = max(abs(np.diag(basis.T@out@basis)-1/64))
    weights = np.zeros((2,2))
    if mode in ("live","tape","echo"):
        # Check each unnormalized branch, including events of zero probability.
        for (z,w,a,b),block in cells.items():
            wa,wb = (1+(-1)**a*lam)/2,(1+(-1)**b*lam)/2
            ma,mb = (lam+(-1)**a*c)/2,(lam+(-1)**b*c)/2
            wanted = expected(ma*wb/4,mb*wa/4,wa*wb/4)
            error = max(error,np.linalg.norm(block-wanted))
    for (_,_,a,b),block in cells.items():
        weights[a,b] += np.trace(block)
    scores = []
    for first,second in ((0,0),(1,0),(1,1)):
        rho = retain(cells,first,second)
        win,ptr,signal = game.pointer(rho)
        scores.append(win)
        error = max(error,signal)
        if mode in ("live","tape","echo","copy","renewal"):
            x,y = c if first else lam,c if second else lam
            if mode in ("renewal","copy"):
                x = y = 0.
            error = max(error,np.linalg.norm(rho-expected(x,y)))
    return dict(flags=[] if error<1e-10 else ["channel"],mode=mode,f=f,depth=d,
                shared=shared,visibility=lam,product=c,signs=weights.tolist(),
                bare=scores[0],one=scores[1],both=scores[2],error=float(error))
