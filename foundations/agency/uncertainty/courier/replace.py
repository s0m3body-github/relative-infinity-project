"""Matrix evolution of the five physical spins and a separate reference."""
from functools import lru_cache
import numpy as np
from quantum.energy_exchange.assembly.memory.transfer import channel as q
from . import ballistic as b


@lru_cache(None)
def contact(edge):
    return q.place(q.gate(),edge,5)


def movement(edges):
    u = np.eye(32)
    for edge in edges:
        u = contact(edge)@u
    return u


def pointer(symbol):
    return (q.I+(1 if symbol[0]=="+" else -1)*q.P[symbol[1]])/2 if symbol!="+I" else q.I/2


def verify(powers,initial,lap,reading):
    u,r = powers[lap],powers[12-lap]
    blank = pointer(initial)
    rest = q.tensor(np.eye(8)/8,blank)
    observable = q.place(q.P[reading[1]],[4],5)
    score = np.zeros(3)
    worst = 0.
    for sign in (-1,1):
        prep = q.tensor((q.I+sign*q.X)/2,rest)
        rho = q.act(prep,u)
        local = (q.I+sign*(1 if reading[0]=="+" else -1)*q.P[reading[1]])/2
        spectator = q.reduced(rho,[0,1,2,3])
        worst = max(worst,np.linalg.norm(rho-np.kron(spectator,local)))
        for k,post in enumerate((rho,(rho+q.act(rho,observable))/2,np.kron(spectator,q.I/2))):
            returned = q.reduced(q.act(post,r),[0])
            score[k] += ((q.I+sign*q.X)@returned).trace().real/4
    # Incoming spin is now half of an entangled pair.
    joint = q.act(np.kron(q.BELL,rest),np.kron(q.I,u))
    pulse = np.kron(q.I,observable)
    foreign = np.kron(q.I,r)
    scores = []
    for state in (joint,(joint+q.act(joint,pulse))/2,
                  np.kron(q.reduced(joint,list(range(5))),q.I/2)):
        overlap = q.reduced(q.act(state,foreign),[0,1])
        scores.append(float((overlap@q.BELL).trace().real))
    worst = max(worst,abs(score[0]-1),abs(score[1]-1),max(0.,max(scores[1:])-.5))
    return dict(lap=lap,axis=reading,baseline=float(score[0]),unread=float(score[1]),
                discard=float(score[2]),bell=scores,error=float(worst))


def evaluate_cell(v,x):
    edges = b.grid(v,x)
    powers = [np.eye(32)]
    unitary = movement(edges)
    for _ in range(12):
        powers.append(unitary@powers[-1])
    worst = np.linalg.norm(powers[-1].conj().T@powers[-1]-np.eye(32))
    successful = {}
    counts = {}
    for meter in ("+I","+X","-X","+Y","-Y","+Z","-Z"):
        polarity = 1 if meter[0]=="+" else -1
        z = b.metrics(b.frames(edges,meter[1]),polarity)
        # Tracing the half-difference gives the entire local contrast tensor.
        delta = q.tensor(q.X/2,np.eye(8)/8,pointer(meter))
        for t,u in enumerate(powers[1:]):
            d = q.act(delta,u)
            expected = (pointer(z["read"][t])-q.I/2 if z["read"][t] else 0.)
            worst = max(worst,np.linalg.norm(q.reduced(d,[4])-expected))
            if t>=10:
                transfer = (q.reduced(d,[11-t])@q.X).trace().real
                yes = z["home" if t==11 else "first"]
                worst = max(worst,abs(1-transfer) if yes else max(0.,transfer))
        if z["both"]:
            lap = z["early"]
            trial = verify(powers,meter,lap,z["read"][lap-1])
            successful[meter] = trial
            worst = max(worst,trial["error"])
        counts[meter] = [k for k in ("both","strong","copy","triple") if z[k]]
    return dict(worst=float(worst),successful=successful,counts=counts)
