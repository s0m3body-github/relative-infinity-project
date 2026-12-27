"""Guessing the launch and the returned reading are different tasks."""
from functools import lru_cache
import numpy as np
from . import access as a, joint as j
from ..swap import quiz, wheels
from quantum.energy_exchange.assembly.memory.transfer import channel as q


@lru_cache(None)
def one_lap(code):
    word = a.letters(code)
    mask = 0
    for i,k in a.EDGES:
        _,word = a.passage.push(word,[(i,k)])
        for site in (i,k):
            mask = 2*mask+int(word[site] in "XY")
    return a.number(word),mask


def counts(body,path):
    ops = dict(path)
    launch = reading = a.number("XIII")
    lost = seen = different = 0
    for t in range(1,13):
        launch,b = one_lap(launch)
        reading,m = one_lap(reading)
        seen += m.bit_count()
        lost += b.bit_count()
        different += (b^m).bit_count()
        reading ^= a.AXES.index(ops.get(t,"I"))<<(2*body)
    if reading or launch!=1:
        raise ArithmeticError("not a noiseless return")
    return seen,lost,different


def pick(body,due):
    paths = j.paths(body,"X",due)
    if not paths:
        return None
    samples = [(counts(body,path),path) for path in paths]
    def best(k):
        detail,path = min(samples,key=lambda row:(row[0][k],len(row[1]),row[1]))
        return dict(taps=path,counts=detail)
    return dict(words=len(paths),initial=best(0),final=best(2))


@lru_cache(None)
def gates():
    return [(q.place(q.gate(),[i+1,k+1],5),
             [q.place(q.Z,[l+1],5) for l in (i,k)]) for i,k in a.EDGES]


def experiment(body,path,rate,sign):
    """No condition on returns. Carry both signs through their noisy circuits."""
    rho = q.tensor((q.I+q.X)/2,(q.I+sign*q.X)/2,np.eye(8)/8)
    steps = dict(path)
    for t in range(1,13):
        for u,errors in gates():
            rho = q.act(rho,u)
            if rate:
                for z in errors:
                    rho = (1-rate)*rho+rate*q.act(rho,z)
        if t in steps:
            op = q.tensor((q.I+q.Z)/2,q.I)+q.tensor((q.I-q.Z)/2,q.P[steps[t]])
            rho = q.act(rho,q.place(op,[0,body+1],5))
    return q.reduced(rho,[0,1])


def dense(body,path,rate,sign=1):
    clean = q.reduced(experiment(body,path,0.,1),[0])
    mx = 2*clean-q.I
    full = experiment(body,path,rate,sign)
    return [float((full@op).trace().real) for op in
            (sign*q.tensor(mx,q.I),sign*q.tensor(q.I,q.X),q.tensor(mx,q.X))]


def responses():
    first = next(x for x in range(1,1<<19) if len(quiz.design(x,19,"clean"))==18)
    menu = quiz.design(first,19,"clean")
    returns = [quiz.receive(first,quiz.turn(first,19,a),19,menu,"clean") for a in menu]
    winners = 0
    off = 0
    for i in range(128):
        target,end = wheels.write(i,[18,18])
        for j in range(128):
            reported = tuple(returns[k] for k in wheels.write(j,[18,18])[0])
            ok = reported==target and end==0
            winners += int(ok)
            off += int(ok and i!=j)
    return dict(first=first,menu=menu,hits=winners,off=off)
