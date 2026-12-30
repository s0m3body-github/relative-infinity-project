"""A reflected coherent pulse per independent sign-and-axis switch."""
from itertools import product
from math import comb,exp,expm1,fsum,hypot,sqrt
from ..switch import GATES,axis
from ...circle import same

PARTS=[str(i) for i in range(101)]
MEANS=(1e-5,.0001,.001,.005,.01,.025,.05,.1,.25,.5,1.)


def odd(mu):
    return -expm1(-2*mu)/2


def fock(mu):
    # Coefficients of |alpha> and |-alpha> differ by (-1)^n.
    prob=[exp(-mu)]
    for j in range(1,65):
        prob.append(prob[-1]*mu/j)
    tail=prob[-1]*(mu/65)/(1-mu/66)
    error=max(abs(fsum(prob)-1),abs(fsum(prob[1::2])-odd(mu)),
              abs(fsum((-1)**i*v for i,v in enumerate(prob))-exp(-2*mu)))
    return dict(error=error,tail=tail)


def blocks(n,p):
    # Each complementary pair counted once by taking the first bit zero.
    for j in range(n):
        a,b=p**j*(1-p)**(n-j),p**(n-j)*(1-p)**j
        if a+b:
            yield comb(n-1,j),a,b


def weights(n,p):
    z=list(blocks(n,p))
    distance=fsum(w*2*sqrt(a*b) for w,a,b in z)
    penalty=fsum(w*4*a*b/(a+b) for w,a,b in z)
    same(distance,(2*sqrt(p*(1-p)))**n)
    assert distance**2<=penalty+1e-12 and penalty<=distance+1e-12
    return dict(distance=distance,penalty=penalty)


def support(n,p,x,y):
    # Trace norm of x rho_even + i y rho_odd by two-dimensional blocks.
    return fsum(w*sqrt((x*x+y*y)*(a+b)**2+8*x*y*a*b) for w,a,b in blocks(n,p))


def direct(n,p):
    # Form both conditional density matrices without the block formula.
    nb=1<<n
    vals=[sqrt(p**i.bit_count()*(1-p)**(n-i.bit_count())) for i in range(nb)]
    matrices=[[[0.]*nb for _ in range(nb)] for _ in range(2)]
    for label in range(nb):
        z=matrices[label.bit_count()%2]
        wave=[v*(-1)**(i&label).bit_count() for i,v in enumerate(vals)]
        for i,u in enumerate(wave):
            for j,v in enumerate(wave):
                z[i][j]+=2*u*v/nb
    err=0.
    for sign,matrix in enumerate(matrices):
        for i,row in enumerate(matrix):
            for j,v in enumerate(row):
                goal=vals[i]*vals[j]*((i==j)+(-1)**sign*(i+j==nb-1))
                err=max(err,abs(v-goal))
    for x,y in ((1.,1.),(.3,.7),(.82,.09)):
        value=0.
        for i in range(nb//2):
            def entry(a,b):
                return x*matrices[0][a][b]+1j*y*matrices[1][a][b]
            a,b,c,d=[entry(j,k) for j,k in product((i,nb-i-1),repeat=2)]
            value+=sqrt(sum(abs(z)**2 for z in (a,b,c,d))+2*abs(a*d-b*c))
        err=max(err,abs(support(n,p,x,y)-value))
        assert value<=sqrt(x*x+y*y+2*x*y*weights(n,p)["penalty"])+1e-10
    return err


def compose(n):
    from ..switch import d
    m=[[0]*2 for _ in range(8)]
    for gates in product(range(8),repeat=n):
        u=d.I
        for g in gates:
            u=d.mul(GATES[g],u)
        i=next(i for i,v in enumerate(GATES) if all(axis(u,k)==axis(v,k) for k in (0,1)))
        m[i][sum(k//4 for k in gates)%2]+=1
    assert all(row[i//4]==8**(n-1) and not row[1-i//4] for i,row in enumerate(m))
    return m


def trial(part):
    j=int(part)
    p=j/200
    return dict(p=p,block=max(direct(n,p) for n in range(1,6)),
                fock=fock(j/20),path=[weights(n,p) for n in range(1,9)],
                echo={str(n):support(n,p,1.,1.) for n in range(1,9)})


def review(rows):
    limits={str(v):[weights(n,odd(v)) for n in range(1,9)] for v in MEANS}
    worst=max(v["block"] for v in rows.values())
    assert worst<1e-10
    return dict(flags=[],block=worst,fock=max(v["fock"]["error"] for v in rows.values()),
                tail=max(v["fock"]["tail"] for v in rows.values()),paths=limits,
                composition=[compose(j) for j in range(1,5)])
