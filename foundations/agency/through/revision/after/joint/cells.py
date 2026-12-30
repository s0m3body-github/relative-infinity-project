"""Resolve all joint probabilities before coarse graining to scores."""
from itertools import product
from math import sqrt
from ..exchange import kraus,d,SIGNS
from .circle import solve,r,PREVIOUS,same

MODES=("source","white","readout")
PARTS=[str(i) for i in range(102)]
GRID=[i/1000 for i in range(708,911)]+[PREVIOUS]
BITS=(0,1)
D=(d.Z,d.X)
KEYS=list(product(BITS,BITS,BITS,SIGNS,SIGNS,SIGNS))


def carry(state,operation):
    # Input tensor order Alice, Bob. Third register is initially |0>.
    if operation in ("return","cooperate","reset"):
        psi=list(state)+[0.]*4
        def swap(s):
            return [s[(i&1)|((i&2)<<1)|((i&4)>>1)] for i in range(8)]
        psi=swap(psi)
        if operation=="return":
            psi=swap(psi)
        if operation=="reset":
            # Trace over the isolated field, prepare an unbiased spin.
            for j,h in product(BITS,repeat=2):
                out=[0.]*4
                out[2*h:2*h+2]=psi[4*j:4*j+2]
                yield .5,out
            return
        if operation=="cooperate":
            # Second device receives the other register plus x and R.
            yield 1.,[psi[0],psi[1],psi[4],psi[5]]
            return
        yield 1.,psi[:4]
    elif operation=="flip":
        yield 1.,d.mul((0.,-1.,1.,0.),state)
    else:
        yield 1.,state


def device(a,m,h,op):
    # k is the raw sharp outcome. Only the matching report can use R.
    table=dict.fromkeys(KEYS,0.)
    for x,y,R in product(BITS,BITS,SIGNS):
        state=kraus(a,R,D[x])
        W=d.linear(r,d.Z,r*(-1)**y,d.X)
        for weight,psi in carry(state,op):
            for z,k,w in product(BITS,SIGNS,SIGNS):
                M=d.mul(d.proj(k,D[z]),d.mul(psi,d.proj(w,W)))
                prob=sum(t*t for t in M)*weight/2
                mean=k if x!=z else k*(m+R*k*h)/(1+R*k*a)
                assert abs(mean)<=1+1e-10
                for s in SIGNS:
                    table[x,z,y,R,s,w]+=prob*(1+s*mean)/2
    return table


def noisy(raw,v,mode):
    if mode=="white":
        return {key:v*p+(1-v)/8 for key,p in raw.items()}
    out=dict.fromkeys(KEYS,0.)
    for (x,z,y,R,S,W),p in raw.items():
        if mode=="source":
            for e in SIGNS:
                out[x,z,y,R,S,e*W]+=p*(1+e*v)/2
        else:
            for i,j in product(SIGNS,repeat=2):
                out[x,z,y,i*R,j*S,W]+=p*(1+i*v)*(1+j*v)/4
    return out


def wiring(tab,op):
    # The reported output interface. For 'write' the complementary
    # measurement is made in advance, before either new input arrives.
    out={}
    for x,z,y,R,S,W in KEYS:
        if op=="overwrite":
            q=sum(tab[x,t,y,R,S,W] for t in BITS)/2
        elif z==x:
            q=sum(tab[x,1-x,y,R,s,W] for s in SIGNS) if R==S else 0.
        else:
            q=tab[x,z,y,R,S,W]
        out[x,z,y,R,S,W]=q
    return out


def difference(a,b):
    return max(abs(a[k]-b[k]) for k in KEYS)


def repeat(tab):
    return sum(R*S*q for (x,z,y,R,S,W),q in tab.items() if z==x)/4


def compare(eta,mode):
    z=solve(eta)
    p,v,u,m=(z[k] for k in ("p","v","a2","m2"))
    h=eta*{"source":1.,"white":v,"readout":v*v}[mode]
    h2=(h-p*r)/(1-p)
    slack=min(1+s*u-abs(m+s*h2) for s in SIGNS)
    f=sqrt(1-eta**2)
    reference={(x,z,y,R,S,W):(1+r*v*eta*R*W*(-1)**(x*y)+
        r*v*(1 if x==z else f)*S*W*(-1)**(z*y)+(x==z)*h*R*S)/8
        for x,z,y,R,S,W in KEYS}

    def target(op):
        return noisy(device(eta,1.,eta,op),v,mode)

    def alternative(op):
        lo,hi=device(r,1.,r,op),device(u,m,h2,op)
        return {k:p*lo[k]+(1-p)*hi[k] for k in KEYS}

    normal=target("keep")
    other=alternative("keep")
    row=dict(slack=slack,h2=h2,h=h,direct=difference(normal,reference),
             mix=difference(other,reference))
    for op in ("return","cooperate"):
        row[op]=max(difference(t,reference) for t in (target(op),alternative(op)))
    for op in ("write","overwrite"):
        row[op]=difference(wiring(normal,op),wiring(other,op))
    memory=(1-p)*(h2-u*m)/(1-u*u)
    for op in ("reset","flip"):
        a,b=target(op),alternative(op)
        row[op]=repeat(b)-repeat(a)
        row[op+"_cell"]=difference(a,b)
        same(row[op],memory*(1 if op=="reset" else 2))
    return row


def trial(part):
    j=2*int(part)
    return {str(eta):{mode:compare(eta,mode) for mode in MODES} for eta in GRID[j:j+2]}


def review(rows):
    results={k:v for row in rows.values() for k,v in row.items()}
    worst={key:max(x[key] for s in results.values() for x in s.values())
           for key in ("direct","mix","return","cooperate","write","overwrite")}
    slack=min(x["slack"] for s in results.values() for x in s.values())
    minimum={key:min(s[key]["reset"] for s in results.values()) for key in MODES}
    return dict(flags=["mismatch"] if max(worst.values())>1e-10 or slack< -1e-10 else [],
                points=len(results),worst=worst,minimum_slack=slack,minimum_reset=minimum,
                example=results["0.821"],previous=results[str(PREVIOUS)])
