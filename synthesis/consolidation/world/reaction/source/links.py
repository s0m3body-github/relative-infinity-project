"""Source and field operators, and reciprocity check in box units."""
from collections import defaultdict
from fractions import Fraction as F
from math import ceil, pi, tau
import numpy as np
from .. import lattice as base

KINDS = ("centre","mixed","common")


def axes(n):
    u = np.arange(n//2+1)*(tau/n)
    return u,np.ix_(*(3*[4*np.sin(u/2)**2]))


PREVIOUS = 1/120


def factor(x,total,alpha):
    return 1-alpha*x-(alpha+1/24)*(total-x)


def squares(n,alpha=PREVIOUS):
    u,p = axes(n)
    total = sum(p)
    x = p[0]
    gx = np.sqrt(x)*n*factor(x,total,alpha)
    g = gx**2
    return u,gx,g+g.swapaxes(0,1)+g.swapaxes(0,2)


def spectrum(kind,n,alpha=PREVIOUS):
    if kind not in KINDS:
        raise ValueError(kind)
    if kind=="centre":
        u,lap,gx = base.symbols("faces",n)
        lam = lap*n**2
        g = gx**2
        norm = g+g.swapaxes(0,1)+g.swapaxes(0,2)
    else:
        u,gx,norm = squares(n,alpha)
        if kind=="mixed":
            lam = base.symbols("faces",n)[1]*n**2
        else:
            lam = norm
    ratio = np.divide(norm,lam,out=np.zeros_like(lam),where=lam>0)
    return dict(u=u,gx=gx,lam=lam,ratio=ratio,norm=norm)


def stencil(alpha=F(1,120)):
    # Build h^2 times the signed Laplacian by exact operator composition.
    zero = (0,0,0)
    p = []
    for i in range(3):
        q = {zero:F(2)}
        for sign in (-1,1):
            q[tuple(sign*int(j==i) for j in range(3))] = F(-1)
        p.append(q)
    def mul(a,b):
        ans = defaultdict(F)
        for d,v in a.items():
            for e,w in b.items():
                ans[tuple(x+y for x,y in zip(d,e))] += v*w
        return ans
    out = defaultdict(F)
    for i in range(3):
        s = defaultdict(F,{zero:F(1)})
        for j,q in enumerate(p):
            for d,v in q.items():
                s[d] -= v*(alpha if i==j else alpha+F(1,24))
        for d,v in mul(p[i],mul(s,s)).items():
            out[d] -= v
    return {d:v for d,v in out.items() if v}


def slope(kind,u,i,forward,alpha=PREVIOUS):
    if kind=="centre":
        return sum((3*float(w)*d[i]/s)*np.roll(u,tuple(-v for v in d),axis=(0,1,2))
                   for d,s,w in base.offsets("faces") if d[i])
    x = u.copy()
    for j in range(3):
        x -= (2*u-np.roll(u,1,j)-np.roll(u,-1,j))*(alpha if i==j else alpha+1/24)
    return np.roll(x,-1,i)-x if forward else x-np.roll(x,1,i)


def conserve(kind):
    # Test the staggered continuity equations on the full real grid.
    a = range(3)
    x = np.zeros((16,)*3)
    x[0,0,0] = 1.
    tensor = [[x*c for c in row] for row in ((1,2,-1),(2,0,3),(-1,3,-2))]
    def vector(v):
        return sum(slope(kind,v[i],i,False) for i in a)
    def stress(t):
        return [sum(slope(kind,t[i][j],j,i==j) for j in a) for i in a]
    v = stress(tensor)
    rho = vector(v)
    t = (.2,.9,-.3,.7)
    d0,d1 = t[1]-t[0],t[2]-t[1]
    d2 = t[3]-t[2]
    def err(z):
        return float(np.max(np.abs(z)))
    def continuity(omit):
        return err(t[1]*rho-t[0]*rho+vector([-d0*r if not omit or i else 0*r
                                            for i,r in enumerate(v)]))
    def balance(d):
        force = stress([[d*q for q in row] for row in tensor])
        return err([-d1*z+d0*z+f for z,f in zip(v,force)])
    lap = vector([slope(kind,x,i,True) for i in a])
    if kind=="common":
        ref = sum(float(w)*np.roll(x,d,axis=(0,1,2)) for d,w in stencil().items())
    else:
        ref = sum((6*float(w)/s)*(np.roll(x,d,axis=(0,1,2))-x)
                  for d,s,w in base.offsets("faces"))
    return dict(residual=max(continuity(False),balance(d1-d0)),omitted=continuity(True),
                misplaced=balance(d2-d1),square_error=err(lap-ref))


def radiate(kind,n,b,sigma,alpha=PREVIOUS):
    dt = sigma/n
    z = spectrum(kind,n,alpha)
    lam,r,gx,norm = (z[k] for k in ("lam","ratio","gx","norm"))
    silent = norm<(1.e-12*n)**2
    g = gx**4
    s = g+g.swapaxes(0,1)+g.swapaxes(0,2)
    del g
    s /= np.where(lam==0,1.,lam**2)
    w = np.full_like(z["u"],2.)
    w[[0,-1]] = 1.
    f = [base.drive(i*dt*b/4,"pulse")[0] for i in range(ceil(1/(b*dt))+1)]
    forcing = 8*pi*np.diff(np.pad(f,2),n=2)
    scale = (tau*b)**6/(10*b)*sum((c*k**3/128)**2 for k,c in enumerate((-56,28,-8,1),1))
    local = np.zeros(3)
    projected = np.zeros(2)
    missing = discrepancy = 0.
    for i in range(0,len(w),5):
        cut = slice(i,i+5)
        l = lam[cut]
        op = 2-dt**2*l
        if np.min(op)<=-2:
            raise ArithmeticError("unstable")
        prev = np.zeros_like(l)
        now = prev.copy()
        for kick in forcing:
            nxt = op*now
            nxt -= prev
            nxt += kick
            prev,now = now,nxt
        v = (1-l*(dt/2)**2)*((now-prev)/dt)**2+l*((now+prev)/2)**2
        v *= w[cut,None,None]*w[None,:,None]*w[None,None,:]/(64*pi*scale)
        a,c = r[cut],s[cut]
        good = ~silent[cut]
        missing += float(v[~good].sum())
        # A spatially constant wave receives zero net kick. Never assign
        # its direction. Keep the local work at other silent frequencies.
        v[l==0] = 0.
        h = np.divide(c,a*a,out=np.zeros_like(a),where=good)
        full = (1-2*a/3+(3*c-a*a)/12,1-2*a/3+(a*a-c)/6,(a-1)*(a+3)/6)
        tt = ((1+h)/4,(3-h)/6,np.zeros_like(a))
        for j,(q,k) in enumerate(zip(full,tt)):
            local[j] += (v*q).sum()
            discrepancy = max(discrepancy,float(np.max(abs(q-k)[good])))
            if j<2:
                projected[j] += (v*k*good).sum()
    return dict(diagonal=float(local[0]),off_diagonal=float(local[1]),trace=float(local[2]),
                projected=projected.tolist(),undefined=missing,max_mode_difference=discrepancy,
                max_difference=float(max(abs(local[:2]-projected))),
                error=(local[:2]-1).tolist(),ratio=[float(r.flat[1:].min()),float(r.max())],
                axis_shear=float(1-r[-1,0,0]),stability=float(dt**2*lam.max()))
