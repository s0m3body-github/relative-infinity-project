"""Published phase summaries and a conditional return-field readout."""
import csv
from math import cos,sin,pi,exp,fsum,log,log1p,sqrt
from pathlib import Path


def load():
    with Path(__file__).with_name("bina.csv").open() as f:
        for row in csv.DictReader(f):
            yield {k:v if k=="figure" else pi/int(v[-1]) if v.startswith("pi/") else float(v)
                   for k,v in row.items()}


DATA=list(load())
M=4000
PARTS=[str(j) for j in range(36)]


def offsets(gamma,n):
    if gamma==0:
        yield 0.,1.
        return
    quad=[(.1834346424956498,.3626837833783620),(.5255324099163290,.3137066458778873),
          (.7966664774136267,.2223810344533745),(.9602898564975363,.1012285362903763)]
    for j in range(n//8):
        for x,w in quad:
            for t in (x,-x):
                yield gamma*((j+.5+t/2)/(n//8)-.5),w/(2*(n//8))


def metrics(a,b,phase,gamma,n):
    laws=[]
    for s in (-1,1):
        p=[0.]*57
        d=[0.]*57
        for t,w in offsets(gamma,n):
            u=a*a+b*b+2*s*a*b*cos(phase+t)
            du=-2*s*a*b*sin(phase+t)
            v=w*exp(-u)
            for i in range(len(p)):
                p[i]+=v
                d[i]+=v*(i/u-1)*du
                v*=u/(i+1)
        assert abs(fsum(p)-1)<1e-12
        laws.append((p,d))
    (p,dp),(q,dq)=laws
    z=p[0]+q[0]
    info=(dp[0]+dq[0])**2/(z*(2-z))
    full=fsum((x+y)**2/(2*(u+v)) for u,v,x,y in zip(p,q,dp,dq))
    return [dict(distance=abs(p[0]-q[0]),information=info),
            dict(distance=fsum(abs(x-y) for x,y in zip(p,q))/2,information=full)]


def grid(a,b,gamma,n):
    angle=list(offsets(gamma,n))
    out=[]
    for t0,weight in offsets(pi/2,n*8):
        phi=pi/4+t0
        off=fsum(w*exp(-a*a-b*b+s*2*a*b*cos(phi+t))/2 for t,w in angle for s in (-1,1))
        out.append((phi,log(off),log1p(-off),log(weight)))
    return out


def posterior(q,k):
    logp=[k*u+(M-k)*v+w for phi,u,v,w in q]
    top=max(logp)
    weights=[exp(v-top) for v in logp]
    total=fsum(weights)
    mean=fsum(row[0]*w for row,w in zip(q,weights))/total
    return mean,sqrt(fsum((row[0]-mean)**2*w for row,w in zip(q,weights))/total)


def invert(q,goal,sd):
    def first(x):
        lo,hi=-1,M+1
        while hi-lo>1:
            k=(lo+hi)//2
            if posterior(q,k)[0]<=x:
                hi=k
            else:
                lo=k
        return hi
    k=first(goal)
    assert 0<k<=M
    closest=min((k-1,k),key=lambda j:abs(posterior(q,j)[0]-goal))
    candidates=list(range(first(goal+.0005),first(goal-.0005)))
    return dict(closest=closest,predicted=posterior(q,closest),mean=candidates,
                joint=[j for j in candidates if abs(posterior(q,j)[1]-sd)<=.0005])


def value(part,n):
    j=int(part)
    row=DATA[j%4]
    a,b=1.12+.005*((j//4)%3-1),.79+.005*((j//12)%3-1)
    info=metrics(a,b,row["phase"],row["gamma"],n)
    for name,v in zip(("on","pnr"),info):
        width=1/sqrt(M*v["information"])
        v.update(fisher_sd=width,phase_residual=row[name]-row["phase"],
                 sd_residual=row[name+"_sd"]-width)
    counts=invert(grid(a,b,row["gamma"],n),row["on"],row["on_sd"])
    return dict(row=row["figure"],a=a,b=b,n=n,metrics=info,counts=counts)


def trial(part):
    return [value(part,n) for n in (32,64,128,256)]


def review(rows):
    out={}
    change=[0.,0.,0.]
    for items in rows.values():
        for i,t in enumerate(items[:-1]):
            c=items[-1]
            for x,y in zip(t["metrics"],c["metrics"]):
                change[i]=max(change[i],*(abs(x[k]-y[k]) for k in y))
            x,y=t["counts"],c["counts"]
            for k in ("closest","mean","joint"):
                assert x[k]==y[k]
            change[i]=max(change[i],*(abs(x-y) for x,y in zip(x["predicted"],y["predicted"])))
    for i,row in enumerate(DATA):
        values=[rows[str(i+4*j)][-1] for j in range(9)]
        z=values[4]
        out[z["row"]]=dict(published=row,reported_inputs=z,
                           possible=sum(bool(x["counts"]["joint"]) for x in values))
    assert change[-1]<1e-9,change
    return dict(flags=[],panels=out,change=change)
