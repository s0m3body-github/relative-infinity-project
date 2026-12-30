"""A third rival can destroy its quantum access on one request."""
from functools import lru_cache
from math import sqrt,hypot,ceil,log
from .circle import T,r,C,END,asymmetric,solve,same,PREVIOUS
from .cells import GRID,PARTS


@lru_cache(None)
def design():
    c=(END-r)/(r-C)
    lo,hi=c-C/END,c
    def gap(b):
        return asymmetric(1.,b,c)[1]-r*(1+c)-b
    assert gap(lo)>0>gap(hi)
    for _ in range(52):
        b=(lo+hi)/2
        if gap(b)>0:
            lo=b
        else:
            hi=b
    b=hi
    t,writer=asymmetric(1.,b,c)
    u,v=sqrt(t),sqrt(1-t)
    first,second=hypot((1+b)*u,c*v),hypot(v,c*u)
    p,q=(1+b)*u/first,c*v/first
    strength=v/second
    arm=[r*(p*u+v*strength),r*(p*u+v),r*(q*v+c*u*u/second)]
    same(arm[0]+b*arm[1]+c*arm[2],writer)
    ideal=b+hypot(1.,c)
    bound=max(writer,r*(1+c)+b,END+b+C*c)
    # Add a numerical safety margin for the printed design.
    return dict(t=t,b=b,c=c,eta=1/hypot(1.,c),ideal=ideal,writer=writer,arm=arm,
                bound=bound+1e-12,h=(1+strength)/2,range=T*(1+b+c),naive=T*(1+2*c),
                critical=(bound+1e-12)/ideal)


def budget(z,visibility,spoiled):
    # On a spoiled trial allow any bounded output. Alternative mean covers
    # every trial, including losses. One-sided 0.01 size, at most 0.1 miss.
    cap=z["bound"]+spoiled*(z["range"]-z["bound"])
    delta=visibility*z["ideal"]-cap
    if delta<=0:
        return None
    return ceil(2*(z["range"]*(sqrt(log(100))+sqrt(log(10)))/delta)**2)


def evaluate(eta):
    z=design()
    a,m,o=z["arm"]
    f=sqrt(1-eta*eta)
    v=z["bound"]/(eta+z["b"]+z["c"]*f)
    # Contact points use the bound before the numerical allowance.
    contact=(z["bound"]-1e-12)/(eta+z["b"]+z["c"]*f)
    w=(1-contact)/(1-m)
    q=(contact*eta-r-w*(a-r))/(END-r)
    p=1-q-w
    err=max(abs(p*i+q*j+w*k-contact*h)
            for i,j,k,h in zip((r,1.,r),(END,1.,C),(a,m,o),(eta,1.,f)))
    hh=r*p+END*q+w*z["h"]
    old=solve(eta)
    return dict(v=v,weights=[p,q,w],error=err,contact=contact,old=old["old"],
                circle=old["v"],repeat=hh,discrepancies=[hh-eta,hh-contact*eta,hh-contact*contact*eta])


def trial(part):
    j=2*int(part)
    return {str(eta):evaluate(eta) for eta in GRID[j:j+2]}


def review(rows):
    results={k:v for row in rows.values() for k,v in row.items()}
    active=[k for k,x in results.items() if min(x["weights"])>=0.]
    z=design()
    budgets={str(s):{str(v):budget(z,v,s) for v in (1.,.995,.99,.989,.98)}
             for s in (0.,.0001,.001,.005,.01)}
    return dict(flags=[],design=z,budgets=budgets,example=results["0.821"],
                previous=results[str(PREVIOUS)],covered=len(active),
                outside=[k for k in results if k not in active],
                minimum_gain=min(x["old"]-x["v"] for x in results.values()),
                residual=max(x["error"] for x in results.values()),
                minimum_repeat_miss=[min(abs(results[k]["discrepancies"][i]) for k in active)
                                     for i in range(3)])
