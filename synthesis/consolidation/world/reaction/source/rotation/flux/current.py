"""The spatial link moment and rotation of the staggered tensor components."""
from itertools import product
import numpy as np
from numba import njit
from .. import local
from ... import links,combined

METRIC = np.array([.5,-2.,-2.,-2.,1.,1.,1.,2.,2.,2.])
OFFSETS = np.array([(0,0,0),(1,0,0),(0,1,0),(0,0,1),(0,0,0),(0,0,0),
                    (0,0,0),(1,1,0),(1,0,1),(0,1,1)],float)/2


@njit
def fields(n,padded,link,spin):
    # Apply the same signed link to the Laplacian and its first moment.
    lap = np.zeros((10,n,n,n))
    total,component = np.zeros_like(lap),np.zeros_like(lap)
    for c in range(10):
        for i in range(n):
            for j in range(n):
                for p in range(len(link)):
                    d = link[p]
                    x,y,z = i+3+int(d[0]),j+3+int(d[1]),3+int(d[2])
                    weight = -n*n*d[3]
                    f = ((i-n//2+OFFSETS[c,0])*d[4]+(j-n//2+OFFSETS[c,1])*d[5]
                         +(OFFSETS[c,2]-n//2)*d[6])
                    # The link midpoint gives the same moment in the interior.
                    # Across the periodic seam average the two chart positions.
                    f -= .5*n*(((x-3)//n)*d[4]+((y-3)//n)*d[5])
                    for k in range(n):
                        a = padded[c,x,y,k+z]
                        lap[c,i,j,k] += weight*(a-padded[c,i+3,j+3,k+3])
                        total[c,i,j,k] += (f+k*d[6])*a
                    if z<3:
                        for k in range(3-z):
                            total[c,i,j,k] += .5*n*d[6]*padded[c,x,y,k+z]
                    elif z>3:
                        for k in range(n+3-z,n):
                            total[c,i,j,k] -= .5*n*d[6]*padded[c,x,y,k+z]
                for p in range(len(spin)):
                    d = spin[p]
                    if int(d[0])!=c:
                        continue
                    src = int(d[1])
                    x,y,z = i+3+int(d[2]),j+3+int(d[3]),3+int(d[4])
                    for k in range(n):
                        component[c,i,j,k] += d[5]*padded[src,x,y,k+z]
                for k in range(n):
                    total[c,i,j,k] += component[c,i,j,k]
    return lap,total,component


@njit
def measure(n,link,r,dt,u,v,w,lu,gu,su,lv,gv,sv):
    # One directed contribution per link crossing a cut, including long diagonals.
    # u, v and w are samples at j, j-1 and j+1. Charges precede tick j.
    out = np.zeros(6)
    lo,hi = n//2-r,n//2+r
    for c in range(10):
        x,y,z = hi-int(OFFSETS[c,0]>0),hi-int(OFFSETS[c,1]>0),hi-int(OFFSETS[c,2]>0)
        e = jg = js = fe = fg = fs = 0.
        for i in range(lo,x+1):
            for j in range(lo,y+1):
                for k in range(lo,z+1):
                    a = (c,i,j,k)
                    e += ((u[a]-v[a])/dt)**2+.5*(u[a]*lv[a]+v[a]*lu[a])
                    jg += gv[a]*u[a]-v[a]*gu[a]
                    js += sv[a]*u[a]-v[a]*su[a]
                for p in range(len(link)):
                    d = link[p]
                    dx,dy,dz = int(d[0]),int(d[1]),int(d[2])
                    start,end = lo,z
                    if lo<=i+dx<=x and lo<=j+dy<=y:
                        if dz>0:
                            start = z+1-dz
                        else:
                            end = lo-1-dz
                    for k in range(start,end+1):
                        a,b = (c,i,j,k),(c,i+dx,j+dy,k+dz)
                        fe += d[3]*(u[a]*(w[b]-v[b])-(w[a]-v[a])*u[b])
                        fg += d[3]*(u[a]*gu[b]-gu[a]*u[b])
                        fs += d[3]*(u[a]*su[b]-su[a]*u[b])
        weight = METRIC[c]
        q = weight*n*n/2
        out[0] += weight*e
        out[1] += weight*jg/(2*dt)
        out[2] += weight*js/(2*dt)
        out[3] += q*fe/dt
        out[4] += q*fg
        out[5] += q*fs
    return out


def interpolant(h,rule):
    if not h:
        return [(0,1.)]
    if rule=="pair":
        return [(0,.5),(int(2*h),.5)]
    if rule!="four":
        raise ValueError(rule)
    return [(int(2*h)*j,a/16) for j,a in zip(range(-1,3),(-1,9,9,-1))]


def component_rows(normal,rule):
    # Infinitesimal active motion of a vector and a symmetric rank-two tensor.
    K = np.cross(normal,np.eye(3)).T
    R = np.zeros((10,10))
    R[1:4,1:4] = K
    for p,(i,j) in enumerate(local.PAIRS,4):
        T = np.zeros((3,3))
        T[i,j] = T[j,i] = 1.
        motion = K@T-T@K
        R[4:,p] = [motion[a,b] for a,b in local.PAIRS]
    for i,j in zip(*np.nonzero(R)):
        gap = OFFSETS[i]-OFFSETS[j]
        for x,y,z in product(*(interpolant(h,rule) for h in gap)):
            yield i,j,x[0],y[0],z[0],.5*R[i,j]*x[1]*y[1]*z[1]


class Meter:
    def __init__(self,n,normal,rule):
        if n<16 or n%2:
            raise ValueError(n)
        self.n = n
        k = np.array(local.NORMALS[normal],float)
        k /= np.linalg.norm(k)
        stencil = links.stencil(combined.ALPHA)
        self.link = np.array([(*d,w,*(np.cross(k,d)*float(w)/4)) for d,w in stencil.items()
                              if any(d)],float)
        self.spin = np.array(list(component_rows(k,rule)),float)
        assert len(self.link)==62

    def check(self,*fields):
        for x in fields:
            if x.shape!=(10,self.n,self.n,self.n) or x.dtype!=np.float64 or not x.flags.c_contiguous:
                raise ValueError("the meter requires ten contiguous double fields")

    def fields(self,u):
        self.check(u)
        return fields(self.n,np.pad(u,((0,0),(3,3),(3,3),(3,3)),mode="wrap"),self.link,self.spin)

    def cut(self,r,dt,u,v,w,now,old):
        if not (3<=r<self.n//2-6 and dt>0 and len(now)==len(old)==3):
            raise ValueError("cut too close to the chart boundary")
        self.check(u,v,w,*now,*old)
        return measure(self.n,self.link,r,dt,u,v,w,*now,*old)
