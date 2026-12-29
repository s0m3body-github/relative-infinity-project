"""Information retained by an imperfect route at a given separated score."""
from itertools import product
from math import log2,sqrt

B = (0,1)


def h(p):
    return -sum(t*log2(t) for t in (p,1-p) if t>0)


def quantum(s):
    if s>sqrt(8)+1e-12:
        raise ValueError("outside quantum range")
    return 1-sqrt(max(0.,2-max(2.,s)**2/4))


def price(s,e,model="ns"):
    g = max(0.,s/2-1) if model=="ns" else quantum(s)
    if g<=2*e:
        return 0.,0.
    return g-2*e,g*(1-h(e/g))


def vertices():
    """Tables indexed by x,y,a,b in lexicographic order."""
    for x0,x1,y0,y1 in product(B,repeat=4):
        yield tuple(int(a==(x0,x1)[x] and b==(y0,y1)[y]) for x,y,a,b in product(B,repeat=4))
    for j,k,l in product(B,repeat=3):
        yield tuple(.5*int(a^b==((x&y)^(j&x)^(k&y)^l)) for x,y,a,b in product(B,repeat=4))


def summary(table):
    p = lambda x,y,a,b:table[8*x+4*y+2*a+b]
    s = 0.
    for x,y in product(B,repeat=2):
        if abs(sum(p(x,y,a,b) for a,b in product(B,repeat=2))-1)>1e-12:
            raise ValueError("mass")
        if (sum(p(x,y,1,b)-p(x,1-y,1,b) for b in B) or
                sum(p(x,y,a,1)-p(1-x,y,a,1) for a in B)):
            raise ValueError("local marginal")
        s += sum((-1)**(a^b^(x&y))*p(x,y,a,b) for a,b in product(B,repeat=2))
    return s,*(sum(p(x,0,1,b) for b in B) for x in B)


def endpoints(v,d):
    """Two distinct constructions. Label includes local program and erasure flag."""
    # Local strategies with score two return exactly the input. On the nonlocal
    # subensemble either erase a flagged fraction or pass a binary symmetric channel.
    def metrics(erase):
        z = [0.,0.,0.]
        for mass,bias,chan in [(1-v,0.,0.)]+(
                [(v*2*d,.5,None),(v*(1-2*d),.5,0.)] if erase else [(v,.5,d)]):
            joint = [[0.,0.],[0.,0.]]
            for a,r in product(B,repeat=2):
                k = float(r==0) if chan is None else (chan if a!=r else 1-chan)
                joint[a][r] = (bias if a else 1-bias)*k
            r = joint[0][1]+joint[1][1]
            z[0] += mass*(joint[0][1]+joint[1][0])
            z[1] += mass*h(r)
            z[2] += mass*(h(r)-sum(sum(row)*h(row[1]/sum(row)) for row in joint if sum(row)))
        return z
    erase,symmetric = metrics(True),metrics(False)
    floor = price(2+2*v,v*d)
    error = max(abs(erase[0]-v*d),abs(symmetric[0]-v*d),
                abs(erase[1]-floor[0]),abs(symmetric[2]-floor[1]))
    return dict(v=v,d=d,floor=list(floor),erase=erase,symmetric=symmetric,error=error)


def channel_grid(probs,den=32):
    """Sweep both asymmetric flip rates at each marginal, including wasted noise."""
    import numpy as np
    err = np.arange(den+1)/den
    u,w = err[:,None],err[None,:]
    def entropy(t):
        log = lambda v:np.log2(np.maximum(1e-100,v))
        return -t*log(t)-(1-t)*log(1-t)
    gap = 0.
    for p in probs:
        y = (1-p)*u+p*(1-w)
        e = (1-p)*u+p*w
        H = entropy(y)
        I = H-(1-p)*entropy(u)-p*entropy(w)
        g = 2*min(p,1-p)
        floor = g*(1-entropy(np.minimum(.5,e/g))) if g else 0
        gap = max(gap,float(np.max(g-2*e-H)),float(np.max(floor-I)))
    return len(probs)*(den+1)**2,gap


def inspect(i):
    f = i/32
    records = list(vertices())
    bias = set()
    deficit = 0.
    for a,b in product(records,repeat=2):
        s,p,q = summary(tuple(f*x+(1-f)*y for x,y in zip(a,b)))
        bias.update((p,q))
        deficit = max(deficit,s/2-1-2*min(p,1-p,q,1-q))
    count,failed = channel_grid(bias)
    rows = [endpoints(f,d/64) for d in range(33)]
    worst = max(deficit,failed,*(r["error"] for r in rows))
    return dict(flags=[] if worst<1e-12 else ["bound"],mixes=len(records)**2,
                choices=count,extrema=len(rows),gap=worst,example=rows[8])
