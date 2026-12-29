"""Exhaustive signed histories. No unsigned-state or likelihood compression."""
from collections import defaultdict
from fractions import Fraction as F
from itertools import product


def audit(a,g,c,r,h,limit=6):
    states = [(i,j,k) for k,i,j in product((-1,1),repeat=3) if not h or k==h]
    # Build separate dense matrices, including temporal evolution after erasures.
    transition = {(act,reply):tuple(tuple(
        (16*(8-r) if not reply else r*(8+c*reply*y*(x if act=="O" else 1)))
        *(8+a*x*b)*(8+g*d*y*e) if f==d else 0
        for x,y,f in states) for b,e,d in states)
        for act,reply in product("IO",(-1,0,1))}

    def iterate(w,mat):
        return tuple(sum(u*m for m,u in zip(row,w)) for row in mat)

    def pay(w):
        p = sum(m for m,(x,_,_) in zip(w,states) if x>0)
        t = sum(m for m,(_,_,z) in zip(w,states) if z>0)
        n = sum(w)
        s,b = 8*max(p,n-p),8*max(t,n-t)
        v = max(s,7*n)
        return s,v,b,s+v,s+b

    records = {("",()):(1,)*len(states)}
    rows,details = {},{}
    for t in range(1,limit+1):
        next_rows = {}
        scores = {}
        fixed,live = defaultdict(int),defaultdict(int)
        for (word,seen),w in records.items():
            for (choice,reply),matrix in transition.items():
                z = iterate(w,matrix)
                if not any(z):
                    continue
                new = word+choice,seen+(reply,)
                next_rows[new] = z
                scores[new] = pay(z)
                fixed[new[0]] += scores[new][0]
                live[new[0],tuple(map(abs,new[1]))] += scores[new][0]
        records = next_rows
        # Maximize over current actions after summing each possible next report.
        for _ in range(t):
            full = defaultdict(lambda: [0]*5)
            ava = defaultdict(int)
            for (word,seen),v in scores.items():
                x = full[word,seen[:-1]]
                for i,u in enumerate(v):
                    x[i] += u
            for (word,mask),v in live.items():
                ava[word,mask[:-1]] += v
            scores = {(word[:-1],prefix):tuple(max(i,j) for i,j in zip(x,full[word[:-1]+"O",prefix]))
                      for (word,prefix),x in list(full.items()) if word.endswith("I")}
            live = {(word[:-1],prefix):max(x,ava[word[:-1]+"O",prefix])
                    for (word,prefix),x in ava.items() if word.endswith("I")}
        den = len(states)*8*(128*256)**t
        x,s,u,p,q = scores["",()]
        rows[t] = dict(signed=F(x,den),fixed=F(max(fixed.values()),den),
                       live=F(live["",()],den),safe=F(s,den),orientation=F(u,den),
                       late=F(x+s-p,2*den),topic=F(x+u-q,2*den))
        best = max(fixed.values())
        details[t] = dict(records=len(records),example=next(k for k,v in fixed.items() if v==best),
                          early=F(x+s,2*den),late=F(p,2*den))
        for i,k in enumerate(("sign","safe","reference","joint","topic")):
            details[t][k] = "".join(w for w in "IO" if full[w,()][i]==scores["",()][i])
    return rows,details
