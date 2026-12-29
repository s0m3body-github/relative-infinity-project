"""Hold signs back until the last measurement. Decouple its price and location."""
from functools import lru_cache
from fractions import Fraction as F
from itertools import combinations

from .body import COST,ROUND,outcomes
from .design import weight
from .channel import A,C,H,margin

NAMES = ("live","count","side","bit","last")


def final(life,z,n):
    if life.loop:
        raise ValueError("the matched survival control requires the one-pass arm")
    def options(state):
        return "".join(a for a in "-IOB" if state[0]>COST[a])

    @lru_cache(None)
    def choices(state,w):
        return {a:life.step(state,1,((w,1),),"IOB","signed",1,a) for a in options(state)}

    @lru_cache(None)
    def terminal(state,pool):
        actions = options(state)
        scores = {w:choices(state,w) for w,k in pool}
        def best(w,menu):
            return max(menu,key=lambda a:scores[w][a][0])
        def gross(menu):
            return sum(k*scores[w][best(w,menu)][0] for w,k in pool)
        def greatest(menus):
            return max(gross(menu) for menu in menus if menu)
        live = greatest(actions)
        count = greatest(["".join(a for a in actions if a!=i) for i in "IO"])
        side = greatest(["".join(a for a in actions if COST[a]==cost) for cost in range(3)])
        bit = greatest(combinations(actions,min(2,len(actions))))
        total = gross(actions)
        if not (total>=count>=live and total>=bit>=side>=live):
            raise ArithmeticError("submenus")
        freq = {a:0 for a in actions}
        for w,k in pool:
            freq[best(w,actions)] += k*sum(w)
        cut = sum(F(freq[a]*gross(a),weight(pool)) for a in actions)
        if cut>live:
            raise ArithmeticError("replay exceeds optimal blind selection")
        # In a common reserve cell even choosing a different head of the same
        # cost cannot change survival, waiting time or charges. Verify every column.
        def real(i):
            return sum(k*scores[w][best(w,actions)][i] for w,k in pool)
        for i in (1,2,3,4,5):
            shuffled = sum(k*freq[a]*scores[w][a][i] for w,k in pool for a in actions)
            if shuffled!=weight(pool)*real(i):
                raise ArithmeticError("unmatched resources")
        details = []
        if total>live:
            for w,k in pool:
                base = 64*ROUND*sum(w)
                details.append(dict(likelihood=F(k*sum(w),weight(pool)),
                      magnitude=[F(abs(margin(w,i)),sum(w)) for i in (A,C,H)],
                      use=best(w,actions),correct={a:F(v[0],base) for a,v in scores[w].items()}))
        return (live,count,side,bit,total,cut,real(1),real(4)),details

    @lru_cache(None)
    def plan(state,t,pool):
        if t==1:
            return terminal(state,pool)[0],""
        table = {}
        for a in options(state):
            v = [0]*8
            v[7] = COST[a]*weight(pool)*64*ROUND**t
            for b,d in life.advance(pool,a,"live"):
                for s,r in outcomes(state,COST[a]):
                    vals,_ = plan(s,t-1,b)
                    for i,x in enumerate(vals):
                        v[i] += d*r*x
            table[a] = v
        act = max(table,key=lambda a:table[a][4])
        return tuple(max(v[i] for v in table.values()) for i in range(4))+tuple(table[act][4:]),act

    start = life.home
    values,action = plan(z,n,start)
    norm = weight(start)*64*ROUND**n
    out = dict(zip((*NAMES,"cut","survival","heads"),(F(x,norm) for x in values)))
    out["first"] = action
    @lru_cache(None)
    def trace(state,t,pool):
        if t==1:
            v,rows = terminal(state,pool)
            if not rows:
                return None
            return v[4]-v[5],state,rows
        _,act = plan(state,t,pool)
        witnesses = []
        for b,f in life.advance(pool,act,"live"):
            for s,r in outcomes(state,COST[act]):
                item = trace(s,t-1,b)
                if item:
                    x,st,details = item
                    witnesses.append((x*f*r,st,details))
        return max(witnesses,key=lambda v:v[0],default=None)

    if values[4]>values[0]:
        x,st,details = trace(z,n,start)
        out["example"] = dict(contribution=x/norm,state=st,branches=details)
    return out
