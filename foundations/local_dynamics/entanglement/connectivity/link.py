"""Two real components at either end of a shared pair. No state-vector package."""
from functools import lru_cache
import math
from ..bell import sign


@lru_cache(maxsize=16384)
def turn(theta,grid):
    # A full analyzer turn changes both signs. The half angle is an assumption.
    u,v = math.cos(theta/2), math.sin(theta/2)
    if grid:
        u,v = round(grid*u), round(grid*v)
    return u,-v,v,u


def product(a,b):
    e,f,g,h = a
    i,j,k,l = b
    return e*i+f*k,e*j+f*l,g*i+h*k,g*j+h*l


def pair(s=1,t=1,anti=False):
    return (0,-s,t,0) if anti else (s,0,0,t)


def apply(a,k,b,reverse=False):
    bt = b[0],b[2],b[1],b[3]
    if reverse:
        return product(a,product(k,bt))
    return product(product(a,k),bt)


def weights(matrix,power):
    return tuple(abs(w)**power for w in matrix)


def allocate(work,m,guard):
    # Keep exactly m tickets. The second version is an adverse, purely global
    # largest-remainder rounding, including its fixed lexicographic tie break.
    d = sum(work)
    if guard:
        def nearest(v):
            return (2*m*v+d)//(2*d)
        a,b = nearest(work[0]+work[1]),nearest(work[0]+work[2])
        ab = min(a,b,max(0,a+b-m,nearest(work[0])))
        return ab,a-ab,b-ab,m-a-b+ab
    units = [m*w//d for w in work]
    rem = [m*w%d for w in work]
    for i in sorted(range(4),key=rem.__getitem__,reverse=True)[:m-sum(units)]:
        units[i] += 1
    return tuple(units)


def contrast(a,b,anti,grid,power):
    if power==0:
        # Saturated local control, shared uniform orientation and sign detectors.
        e = 1-2*abs(math.remainder(a-b,2*math.pi))/math.pi
        return -e if anti else e
    w = weights(apply(turn(a,grid),pair(anti=anti),turn(b,grid)),power)
    return (w[0]+w[3]-w[1]-w[2])/sum(w)


def settings(n):
    for j in range(2*n):
        yield (1+2*(j//2))*math.pi/(2*n), -(((j+1)//2)%n)*math.pi/n


def chain(n,anti,grid,power,delta=0.):
    # Mirrored second analyzer for the ions. I_N is the sum of loss probabilities.
    return sum((1+(1 if anti else -1)*(-1 if j==2*n-1 else 1)*
                contrast(a+delta,-b,anti,grid,power))/2
               for j,(a,b) in enumerate(settings(n)))


def delft(herald,grid,power):
    # Detector labels and printed angles retained. Return oriented correlations.
    return [sign(a,b,herald)*contrast(a*math.pi/2,(-1)**herald*(2*b-1)*3*math.pi/4,
                                     True,grid,power) for a in range(2) for b in range(2)]
