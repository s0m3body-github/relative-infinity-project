"""Online unitary compression of the coherent history of four moving spins."""
import json
from math import pi
import numpy as np
from . import history as h, scope as s, scope_study as source

REFERENCE = json.loads((source.D/"scope.json").read_bytes())["results"]


def span():
    """Error products relative to ideal motion, ignoring their global phases."""
    words = {h.ZERO}
    sizes = [1]
    for edge in h.EDGES:
        words = {h.contact(w,edge)[1] for w in words}
        for site in edge:
            words |= {w[:site]+dict(I="Z",Z="I",X="Y",Y="X")[w[site]]+w[site+1:]
                      for w in words}
        sizes.append(len(words))
    return sizes


def supports(kind,t):
    # Rotate each individual address into a known two-dimensional subspace.
    angles = [t]*7 if kind=="uniform" else [pi,t]+[0]*5
    states,res = s.local.physical(angles)
    states /= np.linalg.norm(states,axis=0)
    basis = np.eye(8)[:,[1,3]]
    if kind=="uniform":
        basis = np.eye(8)[:,:2]
        basis[1:,1] = 1/np.sqrt(7)
    pair = basis.T@states
    return states,pair,max(res,np.linalg.norm(states-basis@pair))


def evolve(kind,index,reverse):
    # Rows are the memory basis, columns are (output spin,input spin).
    # All rotations are fixed before any unknown input is supplied.
    t = source.ANGLES[index]
    states,pair,err = supports(kind,t)
    if reverse:
        pair = pair[::-1]
    labels = [pair[:,np.arange(16)>>(3-i)&1][:,None,:,None] for i in range(4)]
    blocks = np.eye(16,dtype=complex)[None,:,:]
    check = []
    step = 0
    for edge in s.r.EDGES*12:
        blocks = s.r.gate(edge)@blocks
        for site in edge:
            step += 1
            tall = (labels[site]*blocks[None,:,:,:]).reshape(-1,256)
            if step in (1,7,8,9,13,26,155,312):
                u,mem = np.linalg.qr(tall,mode="reduced")
                check.append(float(max(np.linalg.norm(u.conj().T@u-np.eye(len(mem))),
                                       np.linalg.norm(tall-u@mem))))
            else:
                mem = np.linalg.qr(tall,mode="r")
            blocks = mem.reshape(-1,16,16)
    # Purify with an inert reference only for the check and measurement design.
    v = blocks.transpose(0,2,1).reshape(-1,256)/4
    residual = float(max(err,*check,np.linalg.norm(v.T@v.conj()-s.choi(states,12)),
                         np.linalg.norm(np.einsum("aji,ajk->ik",blocks.conj(),blocks)-np.eye(16))))
    old = REFERENCE[f"{kind}-{index}"]
    scores = {}
    for start in ("initial","final"):
        scores[start] = []
        for axis in "XYZ":
            p = s.q.word(axis+"III")
            op = np.kron(p.T,np.eye(16)) if start=="initial" else np.kron(np.eye(16),p)
            scores[start].append(s.norm(v@op@v.conj().T))
    gap = max(abs(a-b) for k in scores for a,b in zip(scores[k],old[k]))
    return dict(flags=[] if residual<1e-10 and gap<1e-6 else ["delivery"],
                residual=residual,old_gap=gap,updates=step,t=t,reverse=reverse,
                checks=check,**scores)
