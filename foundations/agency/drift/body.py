"""One vulnerable receiver, free timekeeping and position control, charged observations."""
from fractions import Fraction as F
from functools import lru_cache

from .channel import D,margin
from .design import routes,start,weight
from ..odds.finance import outcomes
from ..actuator.budget import mass

ROUND = 32*D
COST = {"-":0,"I":1,"O":1,"B":2}


def rank(v):
    return v[0],v[1],-v[4],-v[3],-v[5]


class Life:
    def __init__(self,law,h,loop):
        self.home = start(h)
        self.advance = routes(law)
        self.loop = loop
        self.end = lru_cache(None)(self.end)
        self.solve = lru_cache(None)(self.solve)

    def end(self,z,pool):
        one,two = mass(z,1),mass(z,2)
        out = [0]*7
        for w,k in pool:
            n = sum(w)
            hit = one*(n+abs(margin(w)))
            double = self.loop and 2*two*n>hit
            out[0] += k*(2*two*n if double else hit)
            out[1] += 2*k*n*(two if double else one)
            out[2] += 64*k*n
            out[3] += 64*k*n*double
            # A whole independent donor drives the same policy, with its own pickup.
            out[6] += k*n*(2*two if double else one)
        return tuple(out)

    def step(self,z,t,pool,menu,mode,fee,action):
        nxt = self.advance(pool,action,mode)
        row = [0]*7
        norm = weight(pool)*64*ROUND**t
        row[4] = COST[action]*norm
        row[5] = int(action=="B")*norm
        for state,r in outcomes(z,COST[action]*fee):
            for new,f in nxt:
                v = self.solve(state,t-1,new,menu,mode,fee)[0]
                for i,x in enumerate(v):
                    row[i] += r*f*x
        return tuple(row)

    def solve(self,z,t,pool,menu,mode,fee):
        if not t:
            return self.end(z,pool),""
        values = {a:self.step(z,t,pool,menu,mode,fee,a) for a in "-"+menu
                  if z[0]>fee*COST[a]}
        best = max(values.values(),key=rank)
        return best,"".join(k for k,v in values.items() if v[0]==best[0])

    def read(self,z,t,menu,mode,fee=1):
        values,_ = self.solve(z,t,self.home,menu,mode,fee)
        v = tuple(F(x,weight(self.home)*64*ROUND**t) for x in values)
        if not (0<=v[6]<=v[0]<=v[1]<=v[2]<=1 and v[3]<=v[2] and 2*v[5]<=v[4]<=2*t):
            raise ArithmeticError("accounting")
        return v
