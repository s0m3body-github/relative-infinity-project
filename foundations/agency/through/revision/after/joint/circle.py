"""A supporting plane for preparations limited at one of two stops."""
from math import hypot, sqrt
from ...replay import same

PARTS=[str(i) for i in range(101)]
T=sqrt(2.)
r=1/T
C=T-1
END=sqrt(1-C*C)
W=C/(1+T+2*T*END-4)
PREVIOUS=.8218036539333278


def test(eta,v):
    f=sqrt(1-eta**2)
    p=(v*(1+f)-T)/(1-r)
    return (v*eta-p*r)**2+(v*f-p*r)**2-(1-p)**2


def asymmetric(a,b,c):
    # Classical continuation for x=0, unrestricted for x=1.
    terms=(((a+b)**2,c*c),(0.,b*b),(c*c,a*a))
    def tangent(t):
        values=[sqrt(l*t+h*(1-t)) for l,h in terms]
        slope=sum((l-h)/(2*q) for (l,h),q in zip(terms,values))
        return sum(values)*r,slope*r
    lo,hi=0.,1.
    for _ in range(48):
        t=(lo+hi)/2
        if tangent(t)[1]>0:
            lo=t
        else:
            hi=t
    t=(lo+hi)/2
    value,slope=tangent(t)
    upper=value+max(-t*slope,(1-t)*slope)
    return t,upper


def solve(eta):
    if not r<eta<END:
        return None
    f=sqrt(1-eta**2)
    lo,hi=max(r/eta,T/(1+f)),1.
    assert test(eta,lo)<=1e-14 and test(eta,hi)>=-1e-14
    for _ in range(55):
        v=(lo+hi)/2
        if test(eta,v)>0:
            hi=v
        else:
            lo=v
    v=(lo+hi)/2
    p=(v*(1+f)-T)/(1-r)
    u,k=(v*eta-p*r)/(1-p),(v*f-p*r)/(1-p)
    b=(1-r*(u+k))/(1-r)
    c=k+b
    same(hypot(u,k),1.)
    same(p+(1-p)*(T-k),v)
    same((u+c)*r+b,1+b*T)
    assert 0<p<1 and r<=u and 0<=b and c<=u+1e-12 and k>=C-1e-12
    t,one=asymmetric(u,b,c)
    def old(w):
        return max(2*w+(1-w)*(1+T),2*T*w*END+2*(1-w))/(T*(2*w*eta+(1-w)*(1+f)))
    # The envelope has its smallest ratio at the line crossing.
    return dict(eta=eta,v=v,p=p,a2=u,o2=k,m2=T-k,b=b,c=c,bound=1+b*T,
                ideal=u*eta+b+c*f,old=old(W),registered=old(.419),
                record=hypot(u+b,c),one=one,t=t)


def trial(part):
    grid=[i/1000 for i in range(int(part)*10,min(int(part)*10+10,1001))]
    if part=="100":
        grid.append(PREVIOUS)
    return {str(x):solve(x) for x in grid}


def review(rows):
    z={key:x for group in rows.values() for key,x in group.items()}
    active=[x for x in z.values() if x]
    winner=min(active,key=lambda x:x["v"])
    gain=max(active,key=lambda x:x["old"]-x["v"])
    gaps=[x["eta"] for x in active if x["one"]>x["bound"]+1e-11]
    return dict(flags=[],points=len(z),active=len(active),lowest=winner,largest_gain=gain,
                previous=z[str(PREVIOUS)],example=z["0.8"],one_exceeds=gaps,
                residual=max(abs(x["bound"]-x["ideal"]*x["v"]) for x in active),
                minimum_gain=min(x["old"]-x["v"] for x in active))
