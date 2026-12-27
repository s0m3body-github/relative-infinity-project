"""One circulating mask, fresh source outputs, no access to the carrier at readout."""
from itertools import product
from math import sqrt, comb
import numpy as np


def axes(n):
    # Physical pair basis (L and the encoded partner R). Columns labelled
    # by the P,Q signs, ordered as binary (u,v).
    change = np.array([[1,1,0,0],[0,0,1,-1],[0,0,1,1],[1,-1,0,0]])/sqrt(2)
    result = np.ones((1,1))
    for _ in range(n):
        result = np.kron(result,change)
    return result


def launch(n,renewal):
    pair = np.array([1.,0.,0.,1.])/sqrt(2)
    rho = np.ones((4,4))/4  # |++> on the two incoming controls
    for _ in range(n):
        rho = np.kron(rho,np.eye(4)/4 if renewal else np.outer(pair,pair))
    return rho


def gates(n,renewal,reverse,mode,links):
    # Act on the full physical L,R density matrix and carrier. The dilution
    # of each off-diagonal block is the inner product of outgoing marks.
    rho = launch(n,renewal)
    dim = 4**n
    k = np.arange(4*dim)
    u,v = k//(2*dim),(k//dim)%2
    h = np.array([[1.,1.],[1.,-1.]])/sqrt(2)
    turn = np.kron(h,h)
    for j in range(n):
        bit = 2*4**(n-j-1)
        perm = k^(u*bit)
        signs = 1-2*v*((k//bit)%2)
        if reverse:
            rho = rho[np.ix_(perm,perm)]
        rho *= signs[:,None]
        rho *= signs[None,:]
        if not reverse:
            rho = rho[np.ix_(perm,perm)]
        if j==n-1:
            break
        blocks = rho.reshape(4,dim,4,dim)
        if mode=="fresh":
            rho = np.kron(np.ones((4,4))/4,np.trace(blocks,axis1=0,axis2=2))
        elif mode=="turn":
            for a,b in product(range(4),repeat=2):
                for lane,factor in enumerate(links[j]):
                    if (a^b)&(2>>lane):
                        blocks[a,:,b,:] *= factor
            rho = np.einsum("ca,axby,db->cxdy",turn,blocks,turn,optimize=True)
            rho = np.ascontiguousarray(rho.reshape(4*dim,4*dim))
        else:
            assert mode=="frozen"
    return np.trace(rho.reshape(4,dim,4,dim),axis1=0,axis2=2)


def checks(n,links,reverse):
    # Independent generator construction: enforce n-1 cluster checks
    # on each chain in joint sign coordinates. Keep the last site mixed.
    m = 4**n
    index = np.arange(m)
    rho = np.eye(m)/m
    for j in range(n-1):
        for lane in range(2):
            bit = (2>>lane)*4**(n-j-1)
            mask = (bit>>2) ^ ((bit<<2) if j else 0)
            if reverse:
                mask ^= (1<<lane)*4**(n-j-1)
            signs = np.array([(-1)**((k&mask).bit_count()) for k in range(m)])
            rho += links[j][lane]*signs[:,None]*rho[index^bit]
    return rho


def accuracy(delta):
    return float(.5+np.abs(np.linalg.eigvalsh(delta)).sum()/4)


def count(n,x,y):
    # Absolute difference of two probability laws over the commuting signs.
    m = n-1
    excess = 0.
    for i,j in product(range(n),repeat=2):
        ratio = (1+x)**i*(1-x)**(m-i)*(1+y)**j*(1-y)**(m-j)
        excess += comb(m,i)*comb(m,j)*abs(ratio-1)
    return .5+excess/(4*4**m)


def compare(n,x,y,mode="turn"):
    links = [(x,y)]*(n-1)
    basis = axes(n)
    mixed = np.eye(4**n)/4**n
    states = []
    error = 0.
    for rev in (False,True):
        ordinary = gates(n,True,rev,mode,links)
        wave = gates(n,False,rev,mode,links)
        data = basis.T@wave@basis
        error = max(error,np.linalg.norm(ordinary-mixed),abs(np.trace(wave)-1))
        if mode=="turn":
            error = max(error,np.linalg.norm(data-checks(n,links,rev)))
        states.append(data)
    best = accuracy(states[0]-mixed)
    order = accuracy(states[0]-states[1])
    read = float(.5+np.abs(np.diag(states[0]-mixed)).sum()/4)
    if mode=="turn":
        error = max(error,abs(best-count(n,x,y)),abs(read-.5))
        if x==y==1:
            error = max(error,abs(order-.5-.5*sqrt(1-4**(1-n))))
    else:
        expected = .5 if mode=="fresh" else 1-.5*4**(1-n)
        error = max(error,abs(order-.5),abs(best-expected),abs(read-expected))
    return dict(flags=[] if error<1e-10 else ["density"],error=float(error),
                n=n,turn=mode,x=x,y=y,best=best,ordinary=read,order=order)


def mark(initial,angle,contacts):
    # Overlap computed from an explicit carrier-mark unitary on an
    # independent mark at each position. Repeated contact can undo it.
    blank = np.array([sqrt((1+angle)/2),sqrt((1-angle)/2)])
    env = np.outer(blank,blank) if initial=="pure" else np.diag(blank**2)
    control = np.ones((2,2))/2
    joint = np.kron(control,env)
    cz = np.diag([1.,1.,1.,-1.])
    for event in contacts:
        if event=="hit":
            joint = cz@joint@cz
        elif event=="copy":
            # A permanent copy of the mark in the X basis escapes.
            x = np.kron(np.eye(2),np.array([[0,1],[1,0]]))
            joint = (joint+x@joint@x)/2
        else:
            raise ValueError(event)
    out = np.trace(joint.reshape(2,2,2,2),axis1=1,axis2=3)
    return float(2*out[0,1])
