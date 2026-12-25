"""Smooth moving controller. Use distance as the independent variable inside each gate."""
import sys
import numpy as np
from rip_queue.data import sha
from . import hold as h, local, aperture

DEADLINE = 42.375
ENERGY = {"timed":None,"mid":4.,"high":64.}
ORDERS = (12,24,48)
RES = (8,16,32)
DIRECT = {512:8,1024:32}
FILES = ("pilot.py","pilot_score.py","test_pilot.py")


def sources():
    return {**h.sources(),**{f:sha(local.AREA/f) for f in FILES}}


def shape(s):
    # Derivative is per unit physical distance (or time for a prescribed gate).
    if .25<=s<=.75:
        return 4/3,0.
    z = 4*min(s,1-s)
    return 4/3*z**3*(10+z*(-15+6*z)), (1 if s<.5 else -1)*1280*z*z*(1-z)**2


def cross(x,v,J,E0,steps,audit=True):
    """E0 is half the mass. J is incoming energy, carried between stations.

    For monotone transit integrate the exact energy-reduced equations. Separately
    integrate both signs of k'(y)U and the controller force impulse for checks.
    """
    K = J+.5*v*v
    total,gross,recover,dP = (x*0 for _ in range(4))
    moving = E0 is not None
    def inv(U):
        if not moving:
            return 1.
        if (U.real<=0).any():
            raise ArithmeticError("stalled or reflected, monotone chart invalid")
        return np.sqrt(E0/U)

    def slope(a,b,k,dk):
        U = 1.-np.cos(a)
        r = inv(K-.5*b*b-k*U)
        return b*r,-k*np.sin(a)*r,r,dk*U if audit else 0.

    for i,c in enumerate(h.HEIGHTS["H"]):
        if i:
            drag = 42*inv(K-.5*v*v)
            total = total+drag
            x = x+drag*v
        step = 1/(32*steps)
        for n in range(4*steps):
            def rhs(a,b,s):
                k,dk = shape((n+s)/(4*steps))
                return slope(a,b,c*k,c*dk)
            a,b,r,d = rhs(x,v,0)
            l,m,t,f = rhs(x+.5*step*a,v+.5*step*b,.5)
            u,z,p,g = rhs(x+.5*step*l,v+.5*step*m,.5)
            j,k,q,o = rhs(x+step*u,v+step*z,1)
            x = x+step/6*(a+2*l+2*u+j)
            v = v+step/6*(b+2*m+2*z+k)
            total = total+step/6*(r+2*t+2*p+q)
            if audit and (n<steps or n>=3*steps):
                work = step/6*(d+2*f+2*g+o)
                if n<steps:
                    gross = gross+work
                else:
                    recover = recover-work
                dP = dP-step/6*(r*d+2*t*f+2*p*g+q*o)
        if i==0:
            first = total
    final = K-.5*v*v if moving else J
    return {"x":x,"v":v,"time":total,"first":first,"J":final,"in":gross,"out":recover,"dP":dP}


def fixed(x,v,E,steps,audit=False):
    a = cross(x,v,x*0+(E or 0.),E,steps,audit)
    gap = DEADLINE-a["time"]
    speed = np.sqrt(a["J"]/E) if E else np.ones_like(x)
    return dict(**a,q=a["x"]+gap*a["v"],y=42.25+gap*speed,P=2*(E or 0.)*speed)


def tangent(x,v,E,steps):
    # Holomorphic continuation of the monotone chart, differentiated at real data.
    # The full pullback includes the slider two-form at a common time.
    eps = 1.e-22
    a = fixed(x+1j*eps,v,E,steps)
    b = fixed(x,v+1j*eps,E,steps)
    def det(i,j):
        return (a[i].imag*b[j].imag-a[j].imag*b[i].imag)/eps**2
    area = det("q","v")
    return dict(area=area,full=area+det("y","P"),q=a["q"].real,v=a["v"].real,
                A=a["q"].imag/eps,B=b["q"].imag/eps,C=a["v"].imag/eps,F=b["v"].imag/eps,
                time=a["time"].real)


def inverse(E,n,steps):
    s,weights = np.polynomial.legendre.leggauss(n)
    t = np.linspace(-1.,1.,257)
    a = np.ones_like(t)
    q = h.w*np.concatenate((np.tile(s,n),t,t,a,-a))
    y = h.w*np.concatenate((np.repeat(s,n),a,-a,t,t))
    v = (y-q)/h.T
    x,u,_,_ = h.timed(q-(DEADLINE-42.25)*v,v,"rk",12,back=True)
    for it in range(6):
        b = tangent(x,u,E,steps)
        dx,dv = q-b["q"],v-b["v"]
        err = max(abs(dx).max(),h.T*abs(dv).max())/h.w
        if err<1.e-12 or it==5:
            break
        x = x+(dx*b["F"]-dv*b["B"])/b["area"]
        u = u+(dv*b["A"]-dx*b["C"])/b["area"]
    prob = h.w**2/(4*h.D*h.V*h.T)*np.dot(np.outer(weights,weights).ravel(),1/b["area"][:n*n])
    return dict(probability=float(prob),defect=float(err),min_det=float(b["area"].min()),
                max_det=float(b["area"].max()),full_defect=float(abs(b["full"]-1).max()),
                max_angle=float(abs(x).max()),max_speed=float(abs(u).max()),iterations=it+1,
                latest=float(b["time"].max()))


def direct(E,n,j,steps):
    s = (2*np.arange(n)+1)/n-1
    x,v = np.meshgrid(h.D*s,h.V*np.array_split(s,DIRECT[n])[j])
    x,v = x.ravel(),v.ravel()
    f = fixed(x,v,E,steps,True)
    at = f["time"]<=DEADLINE
    ok = h.aligned(f["q"],f["v"])&at
    J = f["J"]
    W = f["in"]-f["out"]
    dK = .5*(f["v"]**2-v*v)
    spread = np.stack((f["y"]-DEADLINE,f["P"]-2*(E or 0.),x,v,x*x,v*v,x*v,
                       f["q"]**2,f["v"]**2,ok.astype(float)))
    return dict(N=x.size,held=int(ok.sum()),crossed=int(h.aligned(f["x"],f["v"]).sum()),
                free=int(h.aligned(x+v*DEADLINE,v).sum()),late=int((~at).sum()),
                incoming=float(f["in"].sum()),recovered=float(f["out"].sum()),work=float(W.sum()),
                min_J=float(J.min()),min_first=float(f["first"].min()),max_first=float(f["first"].max()),
                max_time=float(f["time"].max()),min_time=float(f["time"].min()),
                max_energy=float(abs(W-dK).max()),
                max_impulse=float(abs(f["P"]-2*E-f["dP"]).max()) if E else 0.,
                sums=spread.sum(axis=1).tolist(),pairs=(spread@spread.T).tolist())


def grid():
    for key in ENERGY:
        for n in reversed(ORDERS):
            for steps in RES[::-1]:
                yield f"{key}_inv_{n}_{steps}"
    for n,r in DIRECT.items():
        for j in range(r):
            for key in ENERGY:
                yield f"{key}_count_{n}_{j}"


def trial(part):
    k,kind,n,j = part.split("_")
    E = ENERGY[k]
    row = inverse(E,int(n),int(j)) if kind=="inv" else direct(E,int(n),int(j),16)
    return dict(part=part,sources=sources(),row=row)


if __name__=="__main__":
    if len(sys.argv)>1:
        aperture.run_trial(trial)
    else:
        from .pilot_score import reduce_trials
        reduce_trials()
