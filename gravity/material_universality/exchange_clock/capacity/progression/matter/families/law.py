"""A common progress rate for each trajectory, clock and momentum."""
import math
import numpy as np

EXPONENTS={"add":1.,"smooth":2.,"quarter":1.25,"third":4/3,"half":1.5,"cubic":3.}
LOOPS={"smooth":0.,"ring":1.,"bounded":-1.,"rotating":1j}
KINDS=("quarter","third","half","cubic","speed","bounded","echo","power","ring","rotating")
NEW=tuple(k for base in KINDS for k in (base,"negative-"+base))+("negative-smooth",)
ALL=("gr","add","smooth")+NEW


def shape(name,t):
    """P, P', P'' as functions of T. P'' at zero for fractional powers is unused."""
    sign=-1. if name.startswith("negative-") else 1.
    k=name.removeprefix("negative-")
    if k=="gr":
        return 0.,0.,0.
    if k in EXPONENTS:
        n=EXPONENTS[k]
        if n==1:
            return sign*t,sign,0.
        if n==2:
            return sign*t*t,2*sign*t,2*sign
        if np.isscalar(t) and t==0:
            return 0.,0.,0.
        return sign*t**n,sign*n*t**(n-1),sign*n*(n-1)*t**(n-2)
    if k=="power":
        return sign*t*t,2*sign*t,2*sign
    if k=="speed":
        q=t*(2-t)
        return sign*q*q,4*sign*q*(1-t),sign*(8-12*q)
    if k=="bounded":
        return sign*t*t/(1+t),sign*t*(2+t)/(1+t)**2,sign*2/(1+t)**3
    if k=="ring":
        return sign*t*t/(1-t),sign*t*(2-t)/(1-t)**2,sign*2/(1-t)**3
    if k=="rotating":
        return sign*t*t/(1+t*t),sign*2*t/(1+t*t)**2,sign*2*(1-3*t*t)/(1+t*t)**3
    if k=="echo":
        return sign*(t*(1-t))**2,sign*2*t*(1-t)*(1-2*t),sign*(2-12*t+12*t*t)
    raise ValueError(name)


def denominator(name,f,t):
    """D, D_T, D_TT, D_f, D_fT holding the other variable fixed."""
    p,d,dd=shape(name,t)
    if name.endswith("power"):
        if np.isscalar(f) and np.isscalar(t) and not (np.iscomplexobj(f) or np.iscomplexobj(t)):
            log=math.log(f)
            D=math.exp(p*log)
        else:
            log=np.log(f)
            D=np.exp(p*log)
        return D,D*log*d,D*log*(dd+log*d*d),D*p/f,D*d*(1+p*log)/f
    return 1+(f-1)*p,(f-1)*d,(f-1)*dd,p,d


def excess(name,f_minus_one,t):
    """D-1, stable also for laboratory potentials and slow orbits."""
    p=shape(name,t)[0]
    if name.endswith("power"):
        return math.expm1(p*math.log1p(f_minus_one))
    return f_minus_one*p


def rate(name,f,q):
    z=np.sqrt(1-q)
    return f*z/denominator(name,f,q/(1+z))[0]


def relay(name,f,g,t):
    """Defect if the same velocity-dependent modification composes over two lapse ratios."""
    D=lambda k: denominator(name,k,t)[0]
    return D(f)*D(g)/D(f*g)-1


def loop(name,f,t,n):
    """Finite causal two-step return. Store two local quadratures and one rate."""
    phase=complex(LOOPS[name.removeprefix("negative-")])
    sign=-1. if name.startswith("negative-") else 1.
    h=sign*(1-f)*t
    A=np.array([[0.,h,0.],[t,t*phase.real,-t*phase.imag],[0.,t*phase.imag,t*phase.real]])
    radius=float(max(abs(np.linalg.eigvals(A))))
    ticks=[]
    x=0j
    rate0=1.
    for _ in range(n):
        ticks.append(rate0)
        rate0,x=1+h*x.real,t*(rate0+phase*x)
    return dict(radius=radius,ticks=ticks)


def flow(name,u,s):
    if not (0<=u<2 and 0<=s<1):
        raise ValueError("outside static chart")
    b=1/(1+u/2)
    f=(1-u/2)*b
    h=(1+u/2)**2
    a=1/(1-u*u/4)
    factor=(h/f)**2
    q=s*factor
    if not q<1:
        raise ValueError("non-timelike")
    z=math.sqrt(1-q)
    t=q/(1+z)
    D,d,dd,hf,hft=denominator(name,f,t)
    N=D+z*d
    if min(D,N)<=0:
        raise ArithmeticError("nonpositive clock denominator or transverse mass")
    R=f*z/D
    M=h*h/f*N/(z*D**2)
    J=factor/z*(1/z+z*dd/N-2*d/D)
    if 1+s*J<=0:
        raise ArithmeticError("nonpositive longitudinal mass")
    H=2*b+a-a*f*((hf+z*hft)/N-2*hf/D)+s*(a+b)*J
    F=R/M*a*(1-f*hf/D)+(a+b)*s
    # At exactly zero velocity only the static term contributes.
    return F,(H+J*F)/(1+s*J) if s else 0.,M,R+s*M
