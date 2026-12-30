"""Averaging a blinded signed permutation with arbitrary receiver memory."""
from itertools import product
from math import sqrt
from random import Random
from .probe import c,d,PAULI,OPS,KEYS,BITS

PARTS=[str(i) for i in range(101)]
GATES=PAULI+tuple(d.mul(OPS["exchange"],p) for p in PAULI)


def axis(u,z):
    a,b,c0,e=u
    v=d.mul((a,c0,b,e),d.mul(c.D[z],u))
    k=int(abs(v[1])>.5)
    return k,1 if v[k]>0 else -1


def vector(rng,n):
    x=[complex(rng.gauss(0,1),rng.gauss(0,1)) for _ in range(n)]
    length=sqrt(sum(abs(t)**2 for t in x))
    return [t/length for t in x]


def random_effect(rng,n):
    # Convex combination of two signed reflections.
    u,v=vector(rng,n),vector(rng,n)
    return [[2*(.7*u[i]*u[j].conjugate()+.3*v[i]*v[j].conjugate())-(i==j)
             for j in range(n)] for i in range(n)]


def check(n,seed):
    rng=Random(seed+45079)
    e=[random_effect(rng,2*n) for _ in BITS]
    psi=vector(rng,4*n)
    ops={"operator":GATES,"rotations":tuple(u for u in GATES if u[0]*u[3]>u[1]*u[2]),
         "diagonal":PAULI}
    gaps=dict.fromkeys(ops,0.)
    gaps["state"]=0.
    for k in BITS:
        diff=0.
        settings={name:[(u,z,axis(u,z)[1]) for u,z in product(group,BITS) if axis(u,z)[0]==k]
                  for name,group in ops.items()}
        for i,j in product(range(2*n),repeat=2):
            a,p=divmod(i,n)
            b,q=divmod(j,n)
            # M is the average of the two Pauli coefficients on the memory.
            m=sum(c.D[z][2*l+t]*e[z][l*n+p][t*n+q] for l,t,z in product(BITS,repeat=3))/4
            goal=c.D[k][2*a+b]*m
            for name,choices in settings.items():
                direct=sum(sign*u[2*l+a]*u[2*t+b]*e[z][l*n+p][t*n+q]
                           for u,z,sign in choices for l,t in product(BITS,repeat=2))/len(choices)
                gaps[name]=max(gaps[name],abs(direct-goal))
                if name=="operator":
                    diff+=(direct-goal)*sum(psi[2*i+l].conjugate()*psi[2*j+t]*c.D[k][2*l+t]
                                            for l,t in product(BITS,repeat=2))
        gaps["state"]=max(gaps["state"],abs(diff))
    return gaps


def paths(eta):
    # A key acts by a half turn before the trusted switch and is accessible
    # only in the 'key' readout. In 'lost' it is discarded.
    values=dict(ordinary=0.,honest=0.,spare=0.,key=0.,lost=0.)
    def late(x,z,y,R,S,W):
        return S*W*(-1)**(z*y)
    for indices in KEYS:
        x,z,y,R,S,W=indices
        K=c.kraus(eta,R,c.D[x])
        Wop=d.proj(W,d.linear(c.r,d.Z,c.r*(-1)**y,d.X))
        def born(u):
            a=d.mul(d.proj(S,c.D[z]),d.mul(u,d.mul(K,Wop)))
            return sum(q*q for q in a)/2
        initial=born(d.I)
        values["ordinary"]+=initial*late(*indices)/2
        for u in GATES:
            k,e=axis(u,z)
            weight=late(x,k,y,R,e*S,W)/16
            values["honest"]+=weight*born(u)
            # Bell outcome of the bypass probe is sampled locally.
            mean=sum((sum(a*b for a,b in zip(u,p))/2)**2*axis(p,z)[1] for p in PAULI)
            values["spare"]+=weight*mean*initial
            for bit in BITS:
                p=born(d.mul(u,PAULI[bit]))
                values["key"]+=weight*(-1)**bit*p/2
                values["lost"]+=weight*p/2
    return values


def trial(part):
    j=int(part)
    runs=[check(n,12*j+n) for n in (1,2,3,5,8)]
    return dict(maxima={k:max(v[k] for v in runs) for k in runs[0]},paths=paths(j/100))


def review(rows):
    for j,z in rows.items():
        t=sqrt(2)*(1+sqrt(1-(int(j)/100)**2))
        c.same(z["paths"],dict(ordinary=t,honest=t,spare=t/2,key=t,lost=0.))
    maxima={k:max(z["maxima"][k] for z in rows.values()) for k in rows["0"]["maxima"]}
    assert max(maxima["operator"],maxima["state"])<1e-10
    return dict(flags=[],maxima=maxima,examples=len(rows)*5,example=paths(.8218),groups=len(rows))
