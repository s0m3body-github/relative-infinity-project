"""Value of a correct local pulse, including every start that dies before producing one."""
from functools import lru_cache
from fractions import Fraction as F

from ..odds.finance import outcomes
from .meter import split, live, correct, counts

ROUND = 32*128


def mass(z,cost):
    return sum(m for _,m in outcomes(z,cost))


def total(n):
    return 4*32*ROUND**n


@lru_cache(None)
def waiting(a,n,loop):
    """Forward occupancy of a skipper. Decide the final route after seeing reserves."""
    worlds = {a:1}
    for _ in range(n):
        next_states = {}
        for z,r in worlds.items():
            for v,w in outcomes(z,0):
                next_states[v] = next_states.get(v,0)+w*r
        worlds = next_states
    return F(sum(r*max(mass(z,1),2*mass(z,2) if loop else 0)
                 for z,r in worlds.items()),2*32**(n+1))


def key(v):
    # Optimize success alone. For descriptive outputs prefer survival, then fewer purchases.
    return v[0],v[1],-v[4],-v[3]


class Case:
    def __init__(self,j,fee,loop):
        self.j,self.fee,self.loop = j,fee,loop
        self.visit = lru_cache(None)(self.visit)
        self.end = lru_cache(None)(self.end)

    def end(self,z,x,y,mode):
        # Denominator 32 times the unnormalized evidence.
        j = self.j
        if mode=="available":
            seq = [0]*5
            for i,u in counts(j,x):
                for h,v in counts(j,y):
                    m = u*v//(live(j,i)*live(j,h))
                    out = self.end(z,i,h,"active")
                    for k in range(5):
                        seq[k] += m*out[k]
            return tuple(seq)
        weight = live(j,x)*live(j,y)
        one,two = mass(z,1),mass(z,2)
        single = (one*correct(j,x,y),one*weight,32*weight,0,0)
        double = (two*weight,two*weight,32*weight,32*weight if z[0]>2 else 0,0)
        if mode=="oracle":
            return one*weight,one*weight,32*weight,0,0
        if mode=="twice":
            return double
        return max((single,double),key=key) if self.loop else single

    def step(self,z,n,x,y,mode,which):
        j = self.j
        if which=="-":
            after = [(128,x,y)]
        elif mode=="available":
            after = [(16,x,y),(7,x+(which=="I"),y+(which=="O"))]
        elif which=="I":
            after = [(w,d,y) for w,d in split(x,j,7)]
        else:
            after = [(w,x,d) for w,d in split(y,j,7)]
        out = [0]*5
        if which!="-":
            weight = 4*16**(x+y) if mode=="available" else live(j,x)*live(j,y)
            out[4] = weight*32*ROUND**n
        for state,r in outcomes(z,self.fee*int(which!="-")):
            for w,u,v in after:
                future = self.visit(state,n-1,u,v,mode)[0]
                for i in range(5):
                    out[i] += r*w*future[i]
        return tuple(out)

    def visit(self,z,n,x,y,mode):
        if not n:
            return self.end(z,x,y,mode),""
        choices = "-"
        if z[0]>self.fee:
            if mode in ("active","available"):
                choices += "IO"
            if mode=="low":
                choices += "I" if x<=y else "O"
        scores = {a:self.step(z,n,x,y,mode,a) for a in choices}
        best = max(scores.values(),key=key)
        ties = "".join(k for k in choices if scores[k][0]==best[0])
        return best,ties

    def row(self,z,n):
        data = {}
        for mode in ("active","available","skip","low","oracle","twice"):
            v,actions = self.visit(z,n,0,0,mode)
            row = tuple(F(x,total(n)) for x in v)
            if not (0<=row[0]<=row[1]<=row[2]<=1 and 0<=row[3]<=row[2] and 0<=row[4]<=n):
                raise ArithmeticError("accounting")
            if mode in ("oracle","twice","low"):
                data[mode] = row[0]
            else:
                data[mode] = row
            if mode=="active":
                data["optimal_first"] = actions
        if not (data["oracle"]>=data["active"][0]>=data["available"][0]>=data["skip"][0]
                and data["active"][0]>=data["low"] and data["skip"][0]==waiting(z,n,self.loop)
                and data["skip"][0]>=max(data["oracle"]/2,data["twice"] if self.loop else 0)):
            raise ArithmeticError(("bounds",z,n,data))
        return data
