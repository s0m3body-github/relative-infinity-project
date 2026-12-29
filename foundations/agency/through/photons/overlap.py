"""Lower convex envelopes over response laws for two swapped count sources."""
from bisect import bisect_left
from math import ceil, floor, fsum, log2, sqrt
from itertools import accumulate


def entropy(x):
    return -sum(z*log2(z) for z in (x,1-x) if z>0)


def point(p,q):
    # p and q are the probabilities of choosing interval one at fixed nuisance.
    p,q = (min(1.,max(0.,x)) for x in (p,q))
    return abs(p-q),(entropy(p)+entropy(q))/2,p*(1-p)+q*(1-q)


def frontier(points):
    hull = []
    for c in sorted(points):
        if hull and c[0]==hull[-1][0]:
            continue
        while len(hull)>1:
            a,b = hull[-2:]
            if (c[1]-b[1])*(b[0]-a[0])>(b[1]-a[1])*(c[0]-b[0]):
                break
            hull.pop()
        hull.append(c)
    return hull


def envelope(points,k):
    return frontier([(v[0],v[k+1]) for v in points])


def at(curve,d):
    if d<0 or d>curve[-1][0]+2e-12:
        raise ValueError("outside input variation")
    if d==0:
        return 0.
    if d>=curve[-1][0]:
        return curve[-1][1]
    j = bisect_left(curve,(d,))
    x,y = curve[j-1]
    u,v = curve[j]
    return y+(v-y)*(d-x)/(u-x)


def lower(d,v):
    if not 0<=d<=v<=1:
        raise ValueError("outside input variation")
    return (d*entropy(v)/(2*v) if v else 0.,d*(1-v))


def pois(mean):
    """Truncate each tail below exp(-72) by Poisson Chernoff bounds."""
    import numpy as np
    if not mean:
        return 0,np.array([1.])
    start = max(0,floor(mean-12*sqrt(mean)))
    stop = ceil(mean+72+12*sqrt(mean+36))
    mid = int(mean)
    w = np.ones(stop-start+1)
    w[mid-start+1:] = np.cumprod(mean/np.arange(mid+1,stop+1))
    w[:mid-start] = np.cumprod(np.arange(mid,start,-1)/mean)[::-1]
    return start,w/fsum(w)


def count_curve(high,low):
    """Law at the likelihood thresholds D>=k, k=1,2,... up to the last atom."""
    import numpy as np
    if not 0<=low<=high:
        raise ValueError("invalid means")
    if high==low:
        return [(0,0,0)]
    a,p = pois(high)
    b,q = pois(low)
    law = np.convolve(p,q[::-1])
    origin = b+len(q)-1-a
    if origin<0:
        return [(0,0,0),(1,0,0)]
    right = list(accumulate(map(float,law[:origin:-1])))[::-1]
    left = list(accumulate(map(float,law[:origin])))[::-1]
    return [(0,0,0)]+[point(v,left[i] if i<len(left) else 0.)
                      for i,v in reversed(list(enumerate(right)))]


def bounds(high,low):
    curve = count_curve(high,low)
    return tuple(envelope(curve,k) for k in (0,1))
