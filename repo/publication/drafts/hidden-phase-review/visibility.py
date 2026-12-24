"""Interval check for a receiver at the exact speed and zero offset.

Standard library. Run after speed.py in the review directory. Uses the same
integer nodes and errors. The analytic tail and scattering inputs are separate.
"""
from fractions import Fraction as Q
import json
from pathlib import Path
import speed as sp
from edges import up, down, trig, exp_lower

v,S,L = sp.v,sp.S,sp.L
DATA = Path(__file__).parent/"data"/"speed.json"


def audit(rows, certificates):
    speed = sp.audit(rows)
    v.require(speed["verified"],"speed proof")
    v.require([(r["n"],r["i"]) for r in certificates]==sp.tasks(),"coverage")
    v.require(v.exp(Q("1.04"))<3 and 8*Q(".6")*3<16,"matrix growth")
    v.require(v.exp(Q(".085"))<Q("1.09"),"small exponent")
    v.require((v.exp(Q(".085"))+1/exp_lower(Q(".085")))/2<Q("1.004"),"cosh")
    v.require((v.exp(Q(".0425"))-1/v.exp(Q(".0425")))/2<Q(".043"),"sinh")
    v.require(8*(Q(".251")*Q("1.004")/2+Q(".5")*Q(".126")*Q(".043"))<Q("1.04"),"central exponent")
    fields = ("gamma_factor","abs_shift","matched_lower","derivative_lo","derivative_hi")
    def bounds(block):
        return {k:(min if k in ("matched_lower","derivative_lo") else max)(r[k] for r in block)
                for k in fields}
    fine = bounds(certificates[1::2])
    return dict(coarse=bounds(certificates[::2]),fine=fine,scale=10**6,
                passed=fine["abs_shift"]<12*10**6 and fine["matched_lower"]>20000)


def central(n,a,h):
    # Reconstruct the unnormalized central entry Y at the positive-height
    # centre. Its real and imaginary magnitudes agree at the reflected root.
    t = v.scale((-h,a),S,2*L)
    p,m = v.exponential(t),v.exponential(v.scale(t,-1,1))
    c = v.scale(v.add(p,m),1,2)
    s = v.scale((p[1]-m[1],m[0]-p[0]),1,2)
    diag = v.prod(v.scale(s,-2,1),c)
    off = c[1],-c[0]
    u = v.scale(diag,1,n)
    k = v.add(u,v.scale(v.prod(u,u),1,2))
    t = v.add(v.ONE,v.scale(u,1,2))
    x,y,z,b = v.ONE,v.ZERO,v.ZERO,v.ONE
    for f in sp.bumps(n):
        q = v.scale(off,f,S*n)
        r = v.add(v.ONE,v.scale(v.prod(q,q),1,2))
        w = v.prod(q,t)
        r2 = v.add(r,k)
        x,y = v.add(v.prod(r,x),v.prod(w,y)),v.add(v.prod(w,x),v.prod(r2,y))
        z,b = v.add(v.prod(r,z),v.prod(w,b)),v.add(v.prod(w,z),v.prod(r2,b))
    entry = v.add(v.prod(x,z),v.prod(y,b))
    factor = v.exponential(v.scale(diag,-4,1),2)
    return entry,v.prod(factor,entry)


def derivative(panel,cell):
    # Bound |F_zeta| throughout the disc from the speed certificate.
    lo,hi = sp.interval(panel["i"])
    y,width = (lo+hi)/2,(hi-lo)/2
    values = panel["values"]
    s = Q(cell["radius"],L)/sp.R
    e = sp.ERROR[panel["n"]]+Q("1e-8")
    tail = 2*(s/4)**sp.MODES/(1-s/4)
    error = tail*(sp.MODES/s+1/(4-s))
    for k in range(1,sp.MODES):
        x,z = sp.transform(values,0,k)
        m,r = sp.transform(values,1,k)
        f = x+y*m,z+y*r
        error += k*s**(k-1)*(e+width*sp.norm((m,r))+(sp.norm(f) if k>1 else 0))
        if k==1:
            first = f
    lo = down((sp.norm(first,False)-error)/sp.R)
    hi = up((sp.norm(first)+error)/sp.R)
    v.require(lo>0,"root derivative")
    return lo,hi


def matching_lower(D,a_lo,a_hi):
    # For |s|<=D<12, retain both positive endpoint terms.
    if D>=12:
        return Q(0)
    k = down(trig(a_lo,1,3))
    c = down(trig(a_lo/2,1,3)/trig(a_lo/2,0,4))
    def part(y):
        e = exp_lower(2*k*y)
        u = down(c*(e-1)/(e+1))
        v.require(0<=u<1,"atan domain")
        return down(u-u**3/3)
    return down(Q(5,3)*(part(12+D)+part(12-D)))


def bound(panel,check=None):
    cell = sp.disc(panel)
    n,i = cell["n"],cell["i"]
    v.require(cell["margin"]>0 and cell["radius"]>0,"Rouche")
    a,h = cell["a"],cell["h"]
    rho = Q(cell["radius"],L)
    lo,hi = Q(a,L)-rho,Q(a,L)+rho
    v.require(Q(".238")<lo<hi<Q(".251") and 0<Q(h,L)-rho<Q(h,L)+rho<Q(".085"),"root box")
    raw,(x,y) = central(n,a,h)
    if check:
        v.require(check(n,a,h)==raw,"independent matrix product")
    err = 3*sp.ERROR[n]+Q("1e-8")+16*rho
    _,right = sp.interval(i)
    sine = v.root(1-right*right)[1]
    real = up(2*sine*(Q(abs(y),S)+err))
    imag = up(2*sine*(Q(abs(x),S)+err))
    # If |gamma| or its reciprocal exceeded g, P=gamma/t+t/gamma
    # would be on or outside the ellipse with these semiaxes.
    def outside(g):
        return (real/(g+1/g))**2+(imag/(g-1/g))**2 >= 1
    def bracket(test,high):
        low = 0
        while high-low>1:
            mid = (high+low)//2
            if test(Q(mid,10000)):
                low = mid
            else:
                high = mid
        r = Q(high,10000)
        v.require(not test(r),"upper bracket")
        return r
    g = bracket(lambda z:z<=1 or outside(z),50000)
    d0,d1 = derivative(panel,cell)
    sinlo,sinhi = down(trig(lo,1,3)),up(trig(hi,1,4))
    tanlo,tanhi = lo/2,up(trig(hi/2,1,4)/trig(hi/2,0,3))
    mass = Q(".6")-2*lo
    # e^(kappa*s) = |gamma| exp(-2 log|Delta|)/(2 sin(a) |F_zeta|).
    high = up(g*v.exp(mass*tanhi)/(2*sinlo*d0))
    inverse = up(2*sinhi*d1*g*v.exp(mass/tanlo))
    D = bracket(lambda z:exp_lower(sinlo*z)<=max(high,inverse),200000)
    def upper(x):
        return -((-x*10**6)//1)
    return dict(n=n,i=i,central=[x,y],gamma_factor=upper(g),abs_shift=upper(D),
                derivative_lo=d0*10**6//1,derivative_hi=upper(d1),
                matched_lower=matching_lower(D,lo,hi)*10**6//1)


if __name__=="__main__":
    rows = json.loads(DATA.read_text())
    result = audit(rows,[bound(row) for row in rows])
    print(json.dumps(result,indent=2))
    v.require(result["passed"],"visibility")
