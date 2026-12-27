"""How many signs vary independently when extra spins can be measured?"""
from functools import lru_cache, reduce
from itertools import product
from math import pi, sqrt
from operator import xor
from . import polarity as p
from .polarity import h,r

M = len(p.SITES)
F = M-8


def checksum(k,word):
    # Two bits per site. Cycle X -> Z -> Y -> X.
    a,b,c,d = [x+2*z for x,z in map(h.p.XZ.get,word)]
    cycle = (0,2,3,1)
    if k==0:
        return 0
    if k==1:
        return a^b^c^d
    if k==2:
        return (a^b^c^d) | ((b^cycle[c]^cycle[cycle[d]])<<2)
    if k==3:
        return (a^b) | ((a^c)<<2) | ((a^d)<<4)
    if k==4:
        return a | (b<<2) | (c<<4) | (d<<6)
    raise ValueError(k)


@lru_cache(None)
def build(k):
    # Each entry gives the supplies wired to that rotation, in order.
    base = tuple(1<<j for j in range(F))
    tail = []
    for j in range(F,M):
        end = p.emit(1 | 1<<j)[0]
        tail.append(1 | checksum(k,end)<<F)
    return F+2*k,base+tuple(tail)


def constraint_rows(plan):
    bins = {}
    for j,x in enumerate(plan):
        while x:
            t = x&-x
            bins[t] = bins.get(t,0) | 2<<j
            x ^= t
    return list(bins.values())


def surviving(plan,access,prior=False):
    # Output comparison leaves spins on the actual subset unrestricted.
    # Reference comparison starts in Bell pairs. Add two free initial
    # exponents for each available reference and require empty output.
    rows = constraint_rows(plan)
    _,bits = p.constraints(h.ZERO,15,len(p.MEETINGS))
    if not prior:
        return M-len(p.eliminate(rows+[v for j,v in enumerate(bits) if not access>>(j//2)&1]))
    end = bits.copy()
    n = M
    for j in range(4):
        if access>>j&1:
            for a in "XZ":
                n += 1
                word = p.emit(0,"I"*j+a+"I"*(3-j))[0]
                for i,x in enumerate(v for letter in word for v in h.p.XZ[letter]):
                    end[i] ^= x<<n
    return n-len(p.eliminate(rows+end))


def local(reuse):
    # Actual opposite rotations on the two participants' consecutive
    # visits to body zero. Average a signed X correlation without conditioning.
    q = r.q
    total = []
    for i,j in product((-1,1),repeat=2):
        if reuse and i!=j:
            continue
        a,b = [r.memories(sign*pi/2)[[1,3],:] for sign in (i,j)]
        rx = (q.I-1j*q.X)/sqrt(2)
        value = 0.
        for x in range(2):
            wave = sum(rx[y,x]*q.tensor(q.I[:,y],a[:,x],b[:,y]) for y in range(2))
            value -= (wave.conj()@q.tensor(q.X,q.Y,q.X)@wave).real/2
        total.append(float(value))
    return sum(total)/len(total)


def body():
    word = p.resolve("body",3)["witness"]
    ask = {(t,i):w for t,i,w in word}
    values = []
    for signs in product((-1,1),repeat=2):
        rho = r.q.word(h.ZERO)/16
        for t,edge in enumerate(p.MEETINGS,1):
            rho = r.q.act(rho,r.gate(edge))
            for i in edge:
                angle = (signs[i] if i<2 else 1)*pi/2
                rho *= r.factors(i,ask.get((t,i),"I"),angle,1.)
        values.append(float(rho.trace().real))
    return word,values


def verify(k,access):
    n,plan = build(k)
    short = tuple((1<<1 if x==1<<2 else x) if k==0 else x%(1<<(n-1)) for x in plan)
    m = access.bit_count()
    size = 2*max(0,m-k)
    out = surviving(plan,access)
    ref = surviving(plan,access,True)
    loss = surviving(short,access)
    flags = []
    if out!=size or ref!=size or (m==k and loss!=1):
        flags.append("visibility")
    if len(p.eliminate(constraint_rows(plan)))!=n or len(p.eliminate(constraint_rows(short)))!=n-1:
        flags.append("supply")
    # Independent exhaustive enumeration of allowed address X/Y positions.
    # Free first 304 bits force zero at positions 2..304 and parity at 1.
    seen,active,examples = set(),[],[]
    for z in range(256):
        d = (z<<F) | (z.bit_count()%2)
        end,s,word = p.emit(d)
        seen.add(end)
        key = reduce(xor,(plan[j] for j in (0,*range(F,M)) if d>>j&1),0)
        if key != checksum(k,end)<<F:
            flags.append("wiring")
        if not key and all(a=="I" or access>>i&1 for i,a in enumerate(end)):
            active.append(d)
            if d:
                examples.append((len(word),end,s,word))
    if len(seen)!=256 or len(active)!=1<<size:
        flags.append("basis")
    # Check every joint nonidentity product at the first exposed size,
    # including a copied address history. All inputs are unpolarized.
    err = 0.
    if m==k+1:
        for _,end,s,word in examples:
            yes = r.expectation(h.ZERO,end,12,word)
            copy = r.expectation(h.ZERO,end,12,word,visibility=0.)
            err = max(err,abs(yes-s),abs(copy))
    if err>1e-10:
        flags.append("amplitudes")
    return dict(flags=flags,error=err,bits=n,rank=out,reference=ref,short=loss,
                example=min(examples) if m==k+1 else None,
                tail=[x>>F for x in plan[F:]],taps=sum(x.bit_count() for x in plan))
