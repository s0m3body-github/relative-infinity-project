"""Online choice from reserve readings and actual signed marks, with no law label."""
from fractions import Fraction as F
from functools import lru_cache
from itertools import product

from ..receipts.bridge import transit
from ..drift.latch import live
from .channel import PAIR,R,likelihood
from .body import forward


def moments(v,h):
    idx = tuple(i for i,s in enumerate(h) if s)
    p,u = likelihood(v,idx,[h[i] for i in idx])
    return p,u*v[0]**(len(h)-idx[-1]) if idx else F(0)


def agreement(laws,h):
    mass,bias = map(sum,zip(*(moments(v,h+(1,1)) for v in laws)))
    return (live((2,6),"O")*(1+R*abs(bias)/mass)-live((2,6),"-"))/2,bias/mass


@lru_cache(None)
def deployment(z):
    return forward(z,"II",1)[0]


class Operator:
    def __init__(self,mode):
        self.laws = {"unknown":PAIR,"relative":PAIR,"fast":PAIR[:1],"slow":PAIR[1:]}[mode]
        self.relative = mode=="relative"
        for name in ("mark","signals","pay","end","plan"):
            setattr(self,name,lru_cache(None)(getattr(self,name)))

    def mark(self,h):
        return tuple(v/len(self.laws) for v in map(sum,zip(*(moments(l,h) for l in self.laws))))

    def signals(self,h):
        out = []
        w = self.mark(h)[0]
        for x,y in product((-1,0,1),repeat=2):
            mask = (R if x else 1-R)*(R if y else 1-R)
            if self.relative:
                # The terminal head sees an unbiased reference under either law.
                joint = [(moments(v,h)[0]*p,moments(v,h)[0]*q)
                         for v in self.laws for p,q in (moments(v,(x,y)),)]
                p,q = (v/len(joint) for v in map(sum,zip(*joint)))
            else:
                p,q = self.mark(h+(x,y))
            a,b = self.mark((x,y))
            out.append((mask*p,mask*q,mask*w*a,mask*w*b))
        if sum(t[0] for t in out)!=w:
            raise ArithmeticError("deployment mass")
        return out

    def pay(self,wait,buy,h):
        # Apply the intact policy also to a pilot from an independent receiver.
        actual = donor = F(0)
        for p,q,a,b in self.signals(h):
            if buy*(p+R*abs(q))>wait*p:
                actual += buy*(p+R*abs(q))
                donor += buy*(a+R*b*(1 if q>=0 else -1))
            else:
                actual += wait*p
                donor += wait*a
        return actual/2,donor/2

    def end(self,z,h):
        a,b = F(0),F(0)
        for u,w in deployment(z).items():
            x,y = self.pay(live(u,"-"),live(u,"O"),h)
            a += w*x
            b += w*y
        return a,b

    def plan(self,z,h,n):
        # Return optimal, all paid, donor for all paid, and externally powered.
        # Probabilities of signs are in the leaves, return masks on these edges.
        if not n:
            x,y = self.end(z,h)
            return x,x,y,x
        idle = charged = routine = donor = free = F(0)
        for s in transit(z,0).keys() | transit(z,1).keys():
            f = transit(z,0).get(s,F(0))
            c = transit(z,1).get(s,F(0))
            none = self.plan(s,h+(0,),n-1)
            idle += f*none[0]
            a,b = (self.plan(s,h+(i,),n-1) for i in (-1,1))
            u,v,w,t = ((1-R)*x+R*(y+z1) for x,y,z1 in zip(none,a,b))
            charged += c*u
            routine += c*v
            donor += c*w
            free += f*t
        return max(idle,charged),routine,donor,free
