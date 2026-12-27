"""Read the emitted memory by amplitudes, retaining no inspection log."""
from functools import lru_cache
import json
from pathlib import Path
from math import pi, sqrt
import numpy as np
from quantum.energy_exchange.assembly.memory.transfer import handoff as h, channel as q
from . import local

D = Path(__file__).parent
OBS = {k:np.kron(q.I,np.kron(v,q.I)) for k,v in q.P.items()}
EDGES = h.route()[0]
SIGN = {"X":"XIII","Y":"YIII","Z":"ZIII","P":"IXXX"}


@lru_cache(None)
def memories(t):
    return local.physical([pi,t,0,0,0,0,0])[0]


@lru_cache(None)
def gate(edge):
    return q.place(q.gate(),edge,4)


@lru_cache(None)
def factors(i,axis,rate,visibility):
    # For |a><b| contract the emitted register with just the observable
    # actually measured on it. Identity discards the register.
    states = memories(rate)
    observable = OBS[axis]*(visibility if axis in "XY" else 1.)
    reduced = (states.conj().T@observable@states).T
    bits = np.arange(16)>>(3-i)&1
    return reduced[bits[:,None],bits]


def expectation(start,end,laps,word,rate=pi/2,visibility=1.):
    rho = q.word(start)/16
    ask = {(t,i):w for t,i,w in word}
    if len(ask)!=len(word):
        raise ValueError("two readings at same spin")
    for t,edge in enumerate(EDGES*laps,1):
        rho = q.act(rho,gate(edge))
        for i in edge:
            rho *= factors(i,ask.pop((t,i),"I"),rate,visibility)
    if ask:
        raise ValueError("unavailable contact")
    return float(np.vdot(q.word(end),rho).real)


def trial(axis,mask):
    table = json.loads((D/"history.json").read_bytes())["results"][axis+str(mask)]
    first,last,laps = SIGN[axis],SIGN[axis.replace("P","X")],11 if axis=="P" else 12
    empty = "IIII"
    old_new = expectation(first,last,laps,())
    err = abs(old_new)
    result = {}
    controls = 0
    for name,p,r in (("initial",first,empty),("final",empty,last),("change",first,last),
                     ("first",first,empty)):
        row = table[name]
        if row is None:
            result[name] = None
            continue
        word = row["word"]
        gain = expectation(p,r,laps,word)*row["sign"]
        erased = expectation(p,r,laps,word,visibility=0.)
        deg = sum(w!="Z" for _,_,w in word)
        faint = expectation(p,r,laps,word,visibility=.8)*row["sign"]
        err = max(err,abs(1-gain),abs(faint-.8**deg),abs(erased) if deg else 0)
        if name!="first":
            for j,(t,i,w) in enumerate(word):
                for v in "IXYZ":
                    if v!=w:
                        changed = word[:j]+[[t,i,v]]+word[j+1:]
                        wrong = expectation(p,r,laps,changed)
                        controls += 1
                        # Deleting a letter must lose a minimum-weight witness.
                        if v=="I":
                            err = max(err,abs(wrong))
                        else:
                            err = max(err,abs(wrong-round(wrong)))
        result[name] = dict(gain=gain,copied=erased,off_diagonal=deg,partial=faint)
    if table["initial"] and table["final"]:
        x,y = table["initial"],table["final"]
        together = expectation(first,last,laps,x["word"]+y["word"])*x["sign"]*y["sign"]
        err = max(err,abs(together-1))
        result["joint"] = (1+result["initial"]["gain"]+result["final"]["gain"]+together)/4
    return dict(**result,controls=controls,old_new=old_new,error=err,flags=[] if err<1e-10 else ["record"])


def last(t):
    # Explicit density matrix on returning spin, old bit and fresh bit.
    # After tracing older contacts the previous unconditioned spin is I/2.
    stamp = memories(t)[[1,3],:]
    rx = (q.I-1j*q.X)/sqrt(2)
    rho = np.zeros((8,8),complex)
    for j in (0,1):
        trail = np.array([q.tensor(q.I[:,k],stamp[:,j],stamp[:,k])*rx[k,j]
                          for k in (0,1)]).sum(axis=0)
        rho += np.outer(trail,trail.conj())/2
    left = ((q.Y+q.Z)/sqrt(2),(q.Y-q.Z)/sqrt(2))
    right = (q.tensor(q.Y,q.Z),-q.tensor(q.I,q.Y))
    def scores(a,b):
        values = [float((rho@q.tensor(x,y)).trace().real)*v for x in left
                  for y,v in zip(right,(a,b))]
        return (*values,sum(values[:3])-values[3])
    raw = scores(1,1)
    direct = [expectation("IIII","YIII",12,[(154,0,"Y"),(155,0,"Z")],t),
              -expectation("IIII","ZIII",12,[(155,0,"Y")],t)]
    score = raw[-1]
    err = max(abs(score-2*sqrt(2)*np.sin(t)),*(abs(v-np.sin(t)) for v in direct))
    return dict(flags=[] if err<1e-10 else ["CHSH"],t=t,correlations=raw[:4],score=score,
                closed=scores(0,0)[-1],without_first=scores(0,1)[-1],
                without_last=scores(0,0)[-1],half_visibility=scores(.5,.5)[-1],
                direct=direct,error=float(err))
