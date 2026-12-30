"""What information is exposed by two returns and a retained reference?"""
from itertools import product
from math import atan2,cos,sin,pi,sqrt
from random import Random
from .carriers import G,inner,sw
from ...circle import same

PARTS=[str(i) for i in range(128)]
INDEX=range(8)


def bit(j,i):
    return ((2*j)>>i)&1


def perfect(j):
    return all(bit(j,i)!=bit(j,k) or abs(inner(G[i],G[k]))<1e-10
               for i in INDEX for k in range(i))


def net(i,j):
    u=sw.d.mul(G[j],G[i])
    return next(k for k in INDEX if all(sw.axis(u,z)==sw.axis(G[k],z) for z in (0,1)))


PAIRS=[[(i,j) for i,j in product(INDEX,repeat=2) if net(i,j)==k] for k in INDEX]


def state(angle):
    c,s=cos(angle),sin(angle)
    return c*c,c*s,c*s,s*s


def tensor(x,y):
    return tuple(x[2*i+k]*y[2*j+l] for i,j,k,l in product(range(2),repeat=4))


def mean(rows):
    return tuple(sum(r)/len(rows) for r in zip(*rows))


def sub(a,b):
    return tuple(x-y for x,y in zip(a,b))


def norm(z,n):
    # Trace norm of a real symmetric difference.
    a=[list(z[i*n:(i+1)*n]) for i in range(n)]
    for _ in range(100):
        v,i,j=max((abs(a[i][j]),i,j) for i in range(n) for j in range(i))
        if v<1e-14:
            return sum(abs(a[k][k]) for k in range(n))
        t=atan2(2*a[i][j],a[i][i]-a[j][j])/2
        c,s=cos(t),sin(t)
        for k in range(n):
            x,y=a[i][k],a[j][k]
            a[i][k],a[j][k]=c*x+s*y,c*y-s*x
        for k in range(n):
            x,y=a[k][i],a[k][j]
            a[k][i],a[k][j]=c*x+s*y,c*y-s*x
    raise ArithmeticError("Jacobi iteration")


def joint(left,right):
    a,b=mean(left),mean(right)
    independent=tensor(a,b)
    dl,dr=[sub(x,a) for x in left],[sub(y,b) for y in right]
    bound=sum(norm(x,2) for x in dl)*sum(norm(y,2) for y in dr)/128
    error=dist=0.
    for pairs in PAIRS:
        delta=sub(mean([tensor(left[i],right[j]) for i,j in pairs]),independent)
        cancel=mean([tensor(dl[i],dr[j]) for i,j in pairs])
        error=max(error,max(map(abs,sub(delta,cancel))))
        dist+=norm(delta,4)/16
    assert dist<=bound+1e-10
    return dict(bound=bound,joint=dist,error=error)


def shared():
    # A common initial bit drives both returned signs. They reveal net exchange.
    rows=[]
    for parity in (0,1):
        p=[0.]*4
        for i,j,b in product(INDEX,INDEX,range(2)):
            if (i//4)^(j//4)==parity:
                p[2*(b^(i//4))+(b^(j//4))]+=1/64
        rows.append(p)
    x=sub(*rows)
    return [abs(x[0]+x[1]),abs(x[0]+x[2]),sum(map(abs,x))/2]


def trial(part):
    j=int(part)
    rng=Random(j+507)
    left=[state(bit(j,i)*pi/2) for i in INDEX]
    group=joint(left,left)
    a=joint(*[[state(rng.uniform(-pi,pi)) for _ in INDEX] for _ in range(2)])
    return dict(**group,perfect=perfect(j),key=[bit(j,i) for i in INDEX],shared=shared(),general=a)


def review(rows):
    keys={i:z["key"] for i,z in rows.items() if z["perfect"]}
    assert len(keys)==2
    for z in rows.values():
        same(z["shared"],[0.,0.,1.])
    return dict(flags=[],perfect=keys,partitions=len(rows),exchange=rows["120"],
                error=max(max(z["error"],z["general"]["error"]) for z in rows.values()),
                tight=max(z["general"]["joint"]-z["general"]["bound"] for z in rows.values()))
