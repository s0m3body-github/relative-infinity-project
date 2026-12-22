"""An integer contour certificate. All transfer and winding arithmetic uses Python ints."""
from functools import lru_cache
from pathlib import Path
import sys
from rip_queue.data import sha
from rip_queue.science import evidence, verdict
from ....shear.summarize import collect

S = 10**24
ONE, ZERO = (S,0), (0,0)
K = 122588185*S//10**8
N = 256
PARTS = 24
GRID = dict(part=list(map(str,range(PARTS))))


def add(a,b):
    return a[0]+b[0], a[1]+b[1]


def mul(a,b):
    return (a[0]*b[0]-a[1]*b[1])//S, (a[1]*b[0]+a[0]*b[1])//S


def div(a,n):
    return a[0]//n, a[1]//n


def exp_small(a):
    # |a| <= 1.1. Horner exponential through degree 32.
    r = ONE
    for j in range(32,0,-1):
        r = add(ONE,div(mul(r,a),j))
    return r


def scaled_exp(a,k):
    r = exp_small(div(a,2**k))
    for _ in range(k):
        r = mul(r,r)
    return r


def bump(i,n):
    d = 16*n*n-i*i
    if d<=0 or 16*n*n>50*d:
        return 0
    return scaled_exp((-(16*n*n*S)//d,0),6)[0]


def normalization():
    # Earlier Simpson bound, reduced by 2^3, plus a discrete bump error.
    n = 512
    a = sum((4 if i%2 else 2)*bump(i,n)**2 for i in range(-4*n+1,4*n))
    # Verify K_true in [K-2e-7,K+2e-7] from I_h/I in [1-1e-7,1+1e-7].
    eps, delta = S//10**7, 2*S//10**7
    target = 4*3*n*S**3
    ok = 5*(K-delta)**2*a < target*(S-eps) and target*(S+eps) < 5*(K+delta)**2*a
    if not ok:
        raise ArithmeticError("normalization")
    return dict(verified=True, numerator=a, denominator=3*n*S*S, K=K, scale=S)


@lru_cache(maxsize=1)
def samples():
    return [K*bump(2*i+1,2*N)//S for i in range(-4*N,0)]


def matrix(a,b):
    return tuple(add(mul(a[i],b[j]),mul(a[i+1],b[j+2])) for i in (0,2) for j in (0,1))


def packet(d,q,scale):
    # Normalized generator [[0,c],[c,d]]. Midpoint I+hA+h²A²/2.
    r = ONE,ZERO,ZERO,ONE
    u = div(d, N)
    w = add(u,div(mul(u,u),2))
    t = add(ONE,div(u,2))
    for g in samples():
        v = (q[0]*g//(scale*N*S), q[1]*g//(scale*N*S))
        a = add(ONE,div(mul(v,v),2))
        b = mul(v,t)
        r = matrix((a,b,b,add(a,w)),r)
    # Even bump, symmetric generator. The second half is the transpose product.
    return matrix((r[0],r[2],r[1],r[3]),r)


def coefficients(a,h):
    # z=(a+i h)/1000. Coordinates are exact at this scale.
    z = -h*S//2000, a*S//2000
    v = exp_small(z)
    w = exp_small((-z[0],-z[1]))
    rho = div(add(v,w),2)
    s = (v[1]-w[1])//2,(w[0]-v[0])//2
    d = mul((-2*s[0],-2*s[1]),rho)
    q = rho[1],-rho[0]
    c = packet(d,q,1)
    o = packet(d,q,2)
    g = scaled_exp((4*d[0],4*d[1]),5)
    gap = ONE,ZERO,ZERO,g
    u = matrix(gap,matrix(c,gap))
    A = add(mul(mul(o[0],o[0]),u[0]),mul(mul(o[1],o[2]),u[3]))
    B = mul(o[0],add(mul(o[1],u[2]),mul(o[2],u[1])))
    return A,B


def rectangle(l,r,d,u):
    return ([(a,d) for a in range(l,r)]+[(r,h) for h in range(d,u)]+
            [(a,u) for a in range(r,l,-1)]+[(l,h) for h in range(u,d,-1)]+[(l,d)])


# cos(theta) bounds in thousandths. Counterclockwise traversal on the global
# box goes DOWN the imaginary axis. The other three sides stay in Re F > 0.
PATHS = {
    "axis": ([(0,h) for h in range(2200,-2201,-4)],-982,-831,2),
    "branch": (rectangle(190,300,45,105),-982,-831,1),
    "j13": (rectangle(225,260,55,73),-832,-831,1),
    "j15": (rectangle(230,270,76,92),-981,-980,1),
}
POINTS = sorted({p for path,_,_,_ in PATHS.values() for p in path})


def winding(points):
    value = 0
    for (x,y),(a,b) in zip(points,points[1:]):
        if y<=0<b and x*b-y*a>0:
            value += 1
        if b<=0<y and x*b-y*a<0:
            value -= 1
    return value


def margin(vertices):
    return max(min(sign*v[i] for v in vertices) for sign in (-1,1) for i in (0,1))


def check(rows):
    results = {}
    for name,(path,left,right,expected) in PATHS.items():
        limit = (80 if name=="axis" else 1)*S
        # F times 1000*S. A and B have already been scaled by S.
        def polygon(c):
            return [tuple(1000*rows[p][0][i]+c*rows[p][1][i] for i in (0,1)) for p in path]
        first = prev = polygon(left)
        count = winding(first+[first[0]])
        best = 10**50
        for c in range(left+1,right+1):
            nxt = polygon(c)
            if name=="axis":
                best = min(best,prev[0][0],prev[-1][0],nxt[0][0],nxt[-1][0])
            for i in range(len(path)-1):
                best = min(best,margin((prev[i],prev[i+1],nxt[i],nxt[i+1])))
            prev = nxt
        results[name] = dict(nodes=len(path),minimum=best,error=limit,scale=1000*S,
                             winding=count,verified=best>limit and count==expected)
    return results


def run(part):
    points = POINTS[int(part)::PARTS]
    return dict(parameters=dict(part=part),source=sha(Path(__file__)),
                samples=[(p,coefficients(*p)) for p in points])


def evaluate():
    source = sha(Path(__file__))
    packets, hashes = collect("recurring-contours-run",GRID,lambda r:r["source"]==source)
    rows = {}
    for (part,),r in packets.items():
        if [tuple(p) for p,_ in r["samples"]] != POINTS[int(part)::PARTS]:
            raise ValueError("contour order")
        rows.update((tuple(p),v) for p,v in r["samples"])
    results = check(rows)
    return dict(source=source,inputs=hashes,normalization=normalization(),contours=results,
                samples=[(p,rows[p]) for p in POINTS],verified=all(a["verified"] for a in results.values()))


if __name__=="__main__":
    if len(sys.argv)==1:
        evidence("summary",evaluate())
    else:
        evidence("reading",run(*sys.argv[1:]))
    verdict("diagnostic")
