"""Laboratory clock enclosures. Floating elliptic integrals only cross-check."""
from math import asin, isqrt, pi, sqrt
from scipy.special import ellipkinc
from . import cut, courier as c
from .isolation_margin import U, PI, up
from .reliability import trig
from ..reflector.batch import run, tests

HERE = c.HERE
FILES = cut.FILES+[HERE/f for f in ("cut.py","observer-cut.json","observer-delivery.json",
    "reliability.py","isolation_margin.py","alignment.py","isolation_bounds.py",
    "test_readiness.py","readiness-protocol.md","readiness-push.json")]
PARTS = ["tests","final"]+[f"edge-{i}" for i in range(32)]


def ratio(d):
    # d is the exact signed gain distance. Use the addition formula at sin^2=3/8.
    p,q = abs(d.numerator),6*d.denominator
    x,y = PI[0]*p//q,up(PI[1]*p,q)
    a,b = isqrt(3*U*U//8),isqrt(5*U*U//8)
    lo,hi = a*trig(y,False)[0],(a+1)*trig(x,False)[1]
    l,h = b*trig(x,True)[0],(b+1)*trig(y,True)[1]
    l,h = (lo+l,hi+h) if d>=0 else (lo-h,hi-l)
    if l<=0 or h>=U**2:
        raise ArithmeticError("angle")
    return 8*l*l//(3*U**3),up(8*h*h,3*U**3)


def duration(m):
    # twice the reciprocal AGM for either branch, at unit incident speed
    l,h = m
    if 0<=l<=h<U:
        a,A = U,U
        b,B = isqrt((U-h)*U),isqrt((U-l)*U)+1
    elif U<l<=h:
        a,A = isqrt(l*U),isqrt(h*U)+1
        b,B = isqrt((l-U)*U),isqrt((h-U)*U)+1
    else:
        raise ValueError("unresolved branch")
    for _ in range(12):
        a,b,A,B = (a+b)//2,isqrt(a*b),up(A+B,2),isqrt(A*B)+1
    return 2*U**2//A,up(2*U**2,b)


def incoming(m):
    # Time to speed .4 on the incoming branch. Bound the midpoint remainder
    # after tan(phi)=sqrt(24)*t. See the derivative bound in collection-math.
    lo,hi = m
    if max(abs(lo-U),abs(hi-U))*1000>U:
        raise ValueError("outside quadrature domain")
    n = 16384
    d = (2*n)**2
    v = 24*U**3*d*d
    a = b = 0
    for i in range(1,2*n,2):
        x = 24*i*i
        a += isqrt(v//((d+x)*(hi*d+(hi-U)*x)))
        b += isqrt(v//((d+x)*(lo*d+(lo-U)*x)))+1
    pad = up(300*U,24*n*n)
    return 2*(a//n-pad)*U//PI[1],up(2*(up(b,n)+pad)*U,PI[0])


def station(j):
    g = c.G[j-1]
    row = dict(j=j,flags=[])
    for key,s in (("pass",c.sample(j-1,1)),("turn",c.sample(j,-1))):
        m = ratio(s-g)
        a,b = duration(m)
        l,h = incoming(m)
        lo,hi = a-h,b-l
        z = c.ratio(s,g)
        arrival = c.delay(s,g)-2*ellipkinc(asin(sqrt(.96/z)) if z<1 else asin(sqrt(.96)),
                                           z if z<1 else 1/z)/(pi*sqrt(max(1.,z)))
        if not (a>2*h and hi<a and b<16*U and lo/U<=arrival<=hi/U):
            row["flags"].append(key)
        row[key] = m
        row[key+"_exit"] = (a,b)
        row[key+"_in"] = (l,h)
        row[key+"_out"] = (lo,hi)
        row[key+"_float"] = arrival
    if row["pass_in"][1]>=row["turn_out"][0]:
        row["flags"].append("temporary window")
    return row


def loss(t):
    # 1 - cos(pi*(1-f)) with f the cumulative tag fraction.
    x,y = 2*U-t,2*U
    a,b = PI[0]*x//y,up(PI[1]*x,y)
    l,h = max(0,(a-trig(b,True)[1])//2),up(b-trig(a,True)[0],2)
    if not 0<=a<=b<PI[0]//2:
        raise ArithmeticError("angle")
    return U-trig(l,False)[1],U-trig(h,False)[0]


def final():
    z = cut.LAST
    t = 2*(26-c.layout("gray")[-1][-1])*U
    l,h = duration(ratio(c.sample(z,-1)-c.G[-1]))
    yes = cut.p.reference(z)
    largest,n = max((cut.position(z,n),n) for n in range(cut.p.H+1) if yes[n])
    edge = cut.offset(1041074,100000)-largest
    early,late = 1743308*U//10**6,1743338*U//10**6
    left,right = loss(early),loss(late)
    x,y = t+l+early,t+h+late
    worst = max(duration((m,m))[1] for m in (U-10**8,U+10**8))
    ok = (left[0]>(edge+2)*(U//cut.Z) and right[1]<(edge-2)*(U//cut.Z)-U//10**8
          and n==2478 and 1129389465*U//10**5<x<y<1129389469*U//10**5
          and worst<32*U)
    return dict(stop=n,ticks=U,losses=[left,right],edge_ticks=cut.Z,edge=[edge-2,edge+2],
                times=[x,y],max_delay=worst,flags=[] if ok else ["bracket"])


def evaluate(part):
    if part=="tests":
        return tests(__package__+".test_readiness")
    if part=="final":
        return final()
    data = [station(j) for j in range(1+int(part.split("-")[1]),c.N,32)]
    return dict(data=data,flags=[s["j"] for s in data if s["flags"]])


def review(rows):
    items = {a["j"]:a for r in rows.values() for a in r.get("data",[])}
    flags,table = [],{}
    for mode in c.MODES:
        slots = c.layout(mode)
        def maximum(ids,extra):
            return [max(items[j][key][k]+value*U for j,key,value in ids)+extra*U for k in (0,1)]
        def sides(suffix):
            return [(j,key+suffix,0) for j,_,_,_ in slots for key in ("pass","turn")]
        ready = maximum(sides("_out"),10)
        separated = maximum(sides("_exit"),10)
        cut_at = maximum([(j,"turn_exit",2*(26-x)) for j,_,_,x in slots],0)
        if not (ready[1]<separated[0] and 2*(ready[0]-10*U)>separated[1]-10*U):
            flags.append(mode)
        table[mode] = dict(ready=ready,separated=separated,cut=cut_at)
    return dict(ticks=U,table=table,flags=flags)


if __name__=="__main__":
    run("observer-readiness",PARTS,FILES,evaluate,review)
