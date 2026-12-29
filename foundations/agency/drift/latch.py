"""Reconstruct every mark conditional on the live-head history. No posterior relabeling."""
from fractions import Fraction as F
from functools import lru_cache
from itertools import product

from ..receipts.bridge import transit

# One or two attempts using distinct readout bodies. Each mask omits unreturned signs.
MASKS = {"-":(("-",64),),"I":(("-",8),("I",56)),"O":(("-",8),("O",56)),
         "B":(("-",1),("I",7),("O",7),("B",49))}
COST = {"-":0,"I":1,"O":1,"B":2}
G = 256*16**2


@lru_cache(None)
def live(z,act):
    return sum((p*sum(transit(s,1).values()) for s,p in transit(z,COST[act]).items()),F(0))


class Audit:
    def __init__(self,a,g,c,h):
        self.worlds = [(x,y,d) for x,y,d in product((-1,1),repeat=3) if not h or d==h]
        self.change = [[(8+a*x*b)*(8+g*d*y*e) if f==d else 0
                        for b,e,f in self.worlds] for x,y,d in self.worlds]
        self.alphabet = {}
        for mask in MASKS:
            self.alphabet[mask] = [(i,j) for i in ((-1,1) if mask in "IB" else (0,))
                                  for j in ((-1,1) if mask in "OB" else (0,))]
        self.likelihood = {(i,j):[(8+c*y*i if i else 16)*(8+c*y*x*j if j else 16)
                           for x,y,d in self.worlds] for i,j in product((-1,0,1),repeat=2)}
        for name in ("posterior","raw","inspect","plan"):
            setattr(self,name,lru_cache(None)(getattr(self,name)))

    def posterior(self,record):
        if not record:
            return (1,)*len(self.worlds)
        w = self.posterior(record[:-1])
        u = [x*y for x,y in zip(w,self.likelihood[record[-1]])]
        return tuple(sum(i*j for i,j in zip(u,col)) for col in self.change)

    def raw(self,masks):
        out = []
        den = len(self.worlds)*G**len(masks)
        for record in product(*(self.alphabet[k] for k in masks)):
            w = self.posterior(record)
            mass = sum(w)
            if not mass:
                continue
            def mean(i):
                return F(abs(sum(v*s[i] for s,v in zip(self.worlds,w))),mass)
            def hits(mark):
                after = self.posterior(record+(mark,))
                inc = sum(v for s,v in zip(self.worlds,after) if s[0]>0)
                return max(inc,sum(after)-inc)
            best = {k:sum(hits(mark) for mark in marks) for k,marks in self.alphabet.items()}
            rates = {a:F(sum(p*best[b] for b,p in mask),mass*G*64) for a,mask in MASKS.items()}
            agree = record[0]==record[-1]
            out.append((F(mass,den),mean(0),mean(1),rates,agree))
        if sum(row[0] for row in out)!=1:
            raise ArithmeticError("missing records")
        return out

    def inspect(self,z,masks):
        rows = self.raw(masks)
        legal = [a for a in MASKS if z[0]>COST[a]]
        survival = {a:live(z,a) for a in legal}
        scores = [{a:p*rate[a]*v for a,v in survival.items()} for p,x,y,rate,b in rows]
        constant = {a:sum(v[a] for v in scores) for a in legal}
        hold = max(constant,key=constant.get)
        best = constant[hold]
        signed = sum(max(v.values()) for v in scores)
        zero = all(x==0 for p,x,y,r,b in rows)
        eligible = zero and masks[0]==masks[-1] and masks[0] in "IO" and len(masks)>=2
        opened = sum((p for p,x,y,r,b in rows if b),F(0))
        act = hold
        gain = F(0)
        if eligible and "I" in legal:
            for a in ("I","O"):
                v = sum(s[a if row[-1] else "-"] for row,s in zip(rows,scores))
                if v>best+gain:
                    act,gain = a,v-best
        mix = {act:opened,"-":1-opened} if gain else {hold:F(1)}
        cut = sum(constant[a]*p for a,p in mix.items())
        still = sum(survival[a]*p for a,p in mix.items())
        contacts = sum(COST[a]*p for a,p in mix.items())
        for fn,expected in ((survival,still),(COST,contacts)):
            trial = sum(p*fn[act if b or not gain else "-"] for p,x,y,r,b in rows)
            if trial!=expected:
                raise ArithmeticError("unmatched")
        if not cut<=best<=best+gain<=signed:
            raise ArithmeticError("quality")
        return dict(zero=zero,opening=opened,which=act,gain=gain,blind=best,last=signed,
                    confidences=sorted(set(row[2] for row in rows),reverse=True),
                    values=(best,signed,signed if zero else best,best+gain,best+gain,cut,still,contacts))

    def plan(self,z,masks,t):
        if t==1:
            v = self.inspect(z,masks)
            return v["values"],""
        trials = {}
        for act,possible in MASKS.items():
            if z[0]<=COST[act]:
                continue
            out = [F(0)]*8
            out[7] = F(COST[act])
            for s,p in transit(z,COST[act]).items():
                for m,r in possible:
                    nxt,_ = self.plan(s,masks+m,t-1)
                    for i,x in enumerate(nxt):
                        out[i] += x*p*r/64
            trials[act] = out
        # Freeze the first maximizer in wait, input, output, both order.
        old = max(trials,key=lambda a:trials[a][0])
        gate = max(trials,key=lambda a:trials[a][3])
        v = tuple(max(u[i] for u in trials.values()) for i in range(4))
        return (*v,trials[old][4],*trials[gate][5:]),gate

    def run(self,z,n):
        values,act = self.plan(z,"",n)
        blind,full,zero,new,freeze,cut,still,contacts = values
        if not cut<=blind<=freeze<=new<=zero<=full:
            raise ArithmeticError("order")
        history = {(z,""):F(1)}
        for t in range(n,1,-1):
            after = {}
            for (s,masks),p in history.items():
                _,a = self.plan(s,masks,t)
                for v,f in transit(s,COST[a]).items():
                    for m,k in MASKS[a]:
                        key = v,masks+m
                        after[key] = after.get(key,F(0))+p*f*k/64
            history = after
        branches = {}
        for (s,masks),p in history.items():
            row = self.inspect(s,masks)
            if row["gain"]:
                branches[s,masks] = dict(mass=p,**row)
        return dict(blind=blind,all=full,zero=zero,latch=new,frozen=freeze,
                    cut=cut,survival=still,attempts=contacts,first=act,branches=branches)
