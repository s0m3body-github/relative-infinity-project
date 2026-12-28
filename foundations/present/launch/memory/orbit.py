"""Integer enclosures of distance to the full harmonic orbit of a finite table."""
from fractions import Fraction
from functools import lru_cache

import numpy as np

MAX=4096
SCALE=10_000_000


def encode(values):
    """Use the archived decimal for each coordinate. One integer unit is 1e-7."""
    return np.array([round(Fraction(str(v))*10**7) for v in values],dtype=np.int64)


@lru_cache(maxsize=1)
def grid():
    """Each quarter uses w=(N+i*k)/(N-i*k). Round each exact power independently."""
    g=np.empty((MAX*4,16),dtype=np.int64)
    for k in range(MAX):
        re,im,den=MAX**2-k*k,2*k*MAX,MAX**2+k*k
        x,y,d=1,0,1
        for j in range(1,9):
            x,y,d=x*re-y*im,x*im+y*re,d*den
            u,v=(2*x*SCALE+d)//(2*d),(2*y*SCALE+d)//(2*d)
            for quadrant in range(4):
                g[k+quadrant*MAX,2*j-2:2*j]=(u,v)
                for _ in range(j%4):
                    u,v=-v,u
    g.flags.writeable=False
    return g


def certified(upper,lower,margin):
    """sqrt(lower) - sqrt(upper) > margin, using Python integer arithmetic."""
    a=int(lower)-int(upper)-margin**2
    return a>0 and a*a>4*int(upper)*margin**2


def bounds(x,b):
    """Return rigorous lower and upper bounds on minimum SQUARED distance.

    Coordinates and table entries are integers in hundredths of detector units.
    Intervals pruned at a coarse level cannot contain a better minimum.
    """
    if (x.ndim!=1 or b.ndim!=2 or len(b)==0 or b.shape[1]!=len(x)
            or len(x) not in range(2,17,2)):
        raise ValueError("invalid orbit sizes")
    for a in (x,b):
        if a.dtype.kind!="i" or a.min() < -200000 or a.max()>200000:
            raise ValueError("noninteger or excessive coordinate")
    x,b=x.astype(np.int64,copy=False),b.astype(np.int64,copy=False)
    squares=x*x+b*b
    total=squares.sum(axis=1)
    if total.max()>80_000_000_000:
        raise ValueError("overflow budget")
    curvature=squares@np.repeat(np.arange(1,len(x)//2+1,dtype=np.int64)**2,2)
    c=np.empty_like(b)
    c[:,::2]=x[::2]*b[:,::2]+x[1::2]*b[:,1::2]
    c[:,1::2]=x[1::2]*b[:,::2]-x[::2]*b[:,1::2]
    g=grid()[:,:len(x)]
    n=8
    stride=MAX//n
    # Error of each endpoint numerator is at most total (see hold.md).
    numerator=total[:,None]*SCALE-2*(c@g[::stride].T)
    upper=int(((numerator.min(axis=1)+total+SCALE-1)//SCALE).min())
    low=(numerator-total[:,None])//SCALE
    left=low
    right=np.roll(low,-1,axis=1)
    candidate=np.minimum(left,right)-(curvature[:,None]+2*n*n-1)//(2*n*n)
    row,k=np.nonzero(candidate<=upper)
    left,right=left[row,k],right[row,k]
    while n<MAX:
        n*=2
        stride//=2
        m=2*k+1
        p=total[row]*SCALE-2*np.einsum("ij,ij->i",c[row],g[m])
        upper=min(upper,int(((p+total[row]+SCALE-1)//SCALE).min()))
        mid=(p-total[row])//SCALE
        left,right=np.concatenate((left,mid)),np.concatenate((mid,right))
        k=np.concatenate((m-1,m))
        row=np.tile(row,2)
        candidate=np.minimum(left,right)-(curvature[row]+2*n*n-1)//(2*n*n)
        keep=candidate<=upper
        row,k,left,right=row[keep],k[keep],left[keep],right[keep]
    return max(0,int(candidate.min())),upper
