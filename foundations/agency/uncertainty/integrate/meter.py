"""Reconstruct the physical observables and implement four local meters."""
from functools import lru_cache, reduce
from itertools import product, combinations
from operator import xor
from math import sqrt
import numpy as np
from ..witness import access, polarity, readout
from ..witness.readout import q


@lru_cache(None)
def products():
    # Keep every term that survives averaging over the actual input wires.
    n,plan = access.build(3)
    saved = {}
    for y in range(256):
        d = (y<<304) | (y.bit_count()%2)
        if reduce(xor,(x for j,x in enumerate(plan) if d>>j&1),0):
            continue
        end,sign,ops = polarity.emit(d)
        assert sign==1 and end not in saved
        letters = {(t,i):w for t,i,w in ops}
        letters.update({(0,i):w for i,w in enumerate(end) if w!="I"})
        saved[end] = letters
    assert n==310 and sorted(saved)==["IIII","XXXX","YYYY","ZZZZ"]
    return tuple(saved[x*4] for x in "ZXY")


def station(i):
    # Local spin, its last record, and two meter spins. Each earlier Q
    # letter is read once on its own register. Its product changes Q's sign.
    short,long,both = products()
    late = max(t for t,j in short if j==i)
    labels = [(0,i),(late,i)]
    def restriction(w):
        return "".join(w[key] for key in labels)
    assert list(map(restriction,products()))==["ZY","XX","YZ"]
    old = {t:w for (t,j),w in long.items() if j==i and (t,j) not in labels}
    assert old=={t:w for (t,j),w in both.items() if j==i and (t,j) not in labels}
    # Actual projective instrument, checked on every input column, in
    # both meter orders. P read first leaves the Q basis available.
    h = (q.X+q.Z)/sqrt(2)
    a,b = q.word("ZY"),q.word("XX")
    worst = np.linalg.norm(a@b-q.word("YZ"))
    for order in ((0,1),(1,0)):
        for earlier in (0,1):
            wave = np.eye(16,dtype=complex)[:,::4]
            for j in order:
                meter = 2+j
                wave = q.place(h,(meter,),4)@wave
                for site,letter in enumerate(restriction(products()[j])):
                    g = q.tensor((q.I+q.Z)/2,q.I)+q.tensor((q.I-q.Z)/2,q.P[letter])
                    wave = q.place(g,(meter,site),4)@wave
                wave = q.place(h,(meter,),4)@wave
            if earlier:
                wave = q.place(q.X,(3,),4)@wave
            for x,y in product(range(2),repeat=2):
                project = (np.eye(4)+(-1)**x*a)@(np.eye(4)+(-1)**(y+earlier)*b)/4
                worst = max(worst,np.linalg.norm(project-wave[2*x+y::4]),abs(np.trace(project)-1))
    # Confirm the one-letter earlier meters, including Y.
    for w in set(old.values()):
        op = q.P[w]
        gate = (q.tensor(q.I+op,q.I)+q.tensor(q.I-op,q.X))/2
        for sign in (-1,1):
            state = q.act(q.tensor((q.I+sign*op)/2,(q.I+q.Z)/2),gate)
            worst = max(worst,abs(np.trace(state@q.tensor(q.I,q.Z))-sign))
    return dict(flags=[] if worst<1e-11 else ["meter"],last=late,old=sorted(old.items()),
                error=float(worst),factors=len(old)+2)


def flight(j):
    terms = products()
    word = terms[j]
    end = "".join(word[0,i] for i in range(4))
    taps = [(t,i,x) for (t,i),x in word.items() if t]
    # Check via the reduced physical seven-rail amplitudes, with and without a log.
    score = readout.expectation("IIII",end,12,taps)
    closed = readout.expectation("IIII",end,12,taps,visibility=0.)
    cuts = [{k for k in set(a)&set(b) if a[k]!=b[k]} for a,b in combinations(terms,2)]
    assert all(c==set(terms[0]) for c in cuts)
    err = max(abs(1-score),abs(closed))
    return dict(flags=[] if err<1e-10 else ["flight"],weight=len(word),score=score,
                closed=closed,error=err,letters=sorted((t,i,x) for (t,i),x in word.items()))


def divisions(a=(0,)):
    if len(a)==8:
        yield a
    else:
        for i in range(max(a)+2):
            yield from divisions(a+(i,))


def partition(labels):
    return .75 if any(labels.count(i)%2 for i in set(labels)) else .875


def check(labels):
    # Check actual Pauli restrictions, including each complementary cut.
    a,b,_ = products()
    indices = sorted(a)
    for i in set(labels):
        for side in (True,False):
            axes = [k for k,l in zip(indices,labels) if (l==i)==side]
            if sum(a[k]!=b[k] for k in axes)%2:
                return .75
    return .875


def joint(x,y):
    # Three random local outcome pairs, fourth fixed by the two products.
    for u in product((1,-1),repeat=3):
        for v in product((1,-1),repeat=3):
            yield (*u,x*u[0]*u[1]*u[2]),(*v,y*v[0]*v[1]*v[2])
