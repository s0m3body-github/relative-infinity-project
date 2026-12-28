"""Online stopping after observations. Calibration and deployment get one deadline."""
from collections import defaultdict
from fractions import Fraction as F

from .policy import DEN, TEST, kernel, condition, mix
from .reset import HALF, B, deployment, readings


class Experiment:
    def __init__(self,total,mode):
        self.h = total
        self.mode = mode
        self.memo = {}

    def solve(self,t,k,state,early,reverse):
        key = (t,k,state,early,reverse)
        if key in self.memo:
            return self.memo[key]
        a,b,c = state
        best = None
        if not k or early:
            p = F(a+b,a+b+c)
            best = mix(deployment(t,p),p),F(0),-1
        if k:
            for sense in range(1+int(reverse)):
                value,spent = F(0),F(1)
                for _,weights in kernel(TEST,sense,True,self.mode):
                    x,y,z = weights
                    weight = F(a*x+b*y+c*z,DEN*(a+b+c))
                    child = condition(state,weights)
                    if sum(child):
                        v,u,_ = self.solve(t-1,k-1,child,early,reverse)
                        value += weight*v
                        spent += weight*u
                if best is None or (value,-spent)>(best[0],-best[1]):
                    best = (value,spent,sense)
        self.memo[key] = best
        return best

    def optimize(self,k,early,reverse=True):
        if not 0<=k<self.h:
            raise ValueError("reserve at least one deployment slot")
        return self.solve(self.h,k,(1,1,2),early,reverse)[0]

    def operate(self,k,early,preset=False):
        # The table is selected by local records. The population tracks the
        # actual producer and sign masses separately to grade the frozen table.
        controls = {}
        def install(t,left,state):
            idx = (t,left,state)
            if idx in controls:
                return
            sense = self.solve(t,left,state,early,True)[2]
            if sense<0:
                a,b,c = state
                controls[idx] = -1,deployment(t,F(a+b,a+b+c))
            else:
                edges = {}
                for letter,weights in kernel(TEST,sense,True,self.mode):
                    dest = condition(state,weights)
                    if sum(dest):
                        edges[letter] = t-1,left-1,dest
                        install(*edges[letter])
                controls[idx] = sense,edges
        start = (self.h,k,(1,1,2))
        install(*start)
        pop = {start:(F(1,4),F(1,4),HALF)}
        release = defaultdict(F)
        score = replay = loads = paid = F(0)
        while pop:
            nxt = defaultdict(lambda:[F(0)]*3)
            for cell,masses in pop.items():
                sense,rules = controls[cell]
                if sense<0:
                    u,v,r = rules
                    a,b,c = masses
                    release[self.h-cell[0]] += a+b+c
                    score += (a+b)*(u+v)/2+c*r
                    replay += (a+b+c)*mix(rules,HALF)
                    if mix(rules,HALF)!=B**cell[0] or u!=v:
                        paid += a+b+c
                else:
                    loads += sum(masses)
                    for letter,weights in readings(self.mode,sense,preset):
                        for i,count in enumerate(weights):
                            if count and masses[i]:
                                nxt[rules[letter]][i] += masses[i]*count/DEN
            pop = nxt
        return dict(value=score,replay=replay,loads=loads,release=dict(release),
                    risk_enabled=paid,states=len(controls))
