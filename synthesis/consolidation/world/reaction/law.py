"""Retarded reaction in units of the initial Kepler length and angular time.

Each derivative is with respect to the same asymptotic time, scaled by the
initial mean motion. The orbit and the wave see the same tensor response.
"""
from fractions import Fraction as F
from math import hypot, sqrt, tau
import numpy as np

KINDS = ("direct","flight","inertial","stored","reverse","receiver")


def pulse(pair):
    """Exact midpoint chain rule on a nonperiodic pulse with a quiet ending."""
    c,s = pair
    norm = int(hypot(c,s))
    if not norm or norm**2 != c*c+s*s:
        raise ValueError(pair)
    c,s = F(c,norm),F(s,norm)
    def turn(x):
        a,b,z = x
        return np.array([c*a-s*b,s*a+c*b,z],object)
    def gen(x):
        return np.array([-2*x[1],2*x[0],F(0)],object)
    zero = np.array([F(0)]*3,object)
    data = [zero]+[np.array(list(map(F,t)),object) for t in
                   [(1,-2,1),(-3,4,0),(2,5,-1),(7,-2,3),(-1,4,6),(3,2,-1)]]+[zero]
    def at(j):
        return data[j] if 0<=j<len(data) else zero
    def cell(j):
        b,d = at(j),at(j+1)
        return (b+d)/2,d-b
    d = 3
    stored_e = stored_j = previous = F(0)
    tail = missing = bad = F(0)
    for j in range(len(data)+d+1):
        b,u = cell(j)
        old,w = map(turn,cell(j-d))
        a,v = (b+old)/2,(u+w)/2
        # Directly sum all occupied cells at the new cut.
        cells = [cell(i) for i in range(j+1-d,j+1)]
        energy = sum(x@x for _,x in cells)/4
        angular = sum(gen(y)@x for y,x in cells)/4
        endpoint = gen(at(j+1))@turn(at(j+1-d))/4
        if u@v-v@v!=energy-stored_e or gen(b)@v-gen(a)@v!=angular+endpoint-stored_j:
            raise ArithmeticError("source and two stores disagree")
        missing = max(missing,abs(endpoint-previous))
        previous = endpoint
        stored_e, stored_j = energy,angular+endpoint
        if j>=len(data)-1:
            tail += v@v
        # Flip the returning axes at this step. Differencing and transport disagree.
        delta = (-turn(at(j+1-d))-turn(at(j-d)))-w
        bad = max(bad,delta@delta)
    return dict(balanced=stored_e==stored_j==0,missing_endpoint=float(missing),
                empty_tail=float(tail),changing_frame=float(bad))


def dot(x,y):
    return np.sum(x*y,axis=-1)


def generator(q):
    return np.stack((-2*q[...,1],2*q[...,0],0*q[...,2]),axis=-1)


def rotate(q,angle):
    c,s = np.cos(angle),np.sin(angle)
    x,y,z = np.moveaxis(q,-1,0)
    return np.stack((c*x-s*y,s*x+c*y,z),axis=-1)


def products(r,s):
    x,y = np.moveaxis(r,-1,0)
    a,b = np.moveaxis(s,-1,0)
    return np.stack((x*a-y*b,x*b+y*a,(x*a+y*b)/sqrt(3)),axis=-1)


def jets(r,v):
    """Cartesian Newtonian equations, differentiated through fifth order."""
    d = dot(r,r)
    h = dot(r,v)/d
    u = d**(-1.5)
    w = dot(v,v)/d
    ud = -3*h*u
    hd = w-u-2*h*h
    udd = -3*(hd*u+h*ud)
    hdd = -2*h*(w+u)-ud-4*h*hd
    uddd = -3*(hdd*u+2*hd*ud+h*udd)
    u,ud,udd,uddd = [np.asarray(c)[...,None] for c in (u,ud,udd,uddd)]
    a = -u*r
    j = -ud*r-u*v
    b = -udd*r-2*ud*v-u*a
    c = -uddd*r-3*udd*v-3*ud*a-u*j
    return (products(r,r)/2,products(r,v),products(r,a)+products(v,v),
            products(r,j)+3*products(v,a),
            products(r,b)+4*products(v,j)+3*products(a,a),
            products(r,c)+5*products(v,b)+10*products(a,j))


def force(r,fifth):
    """Negative transpose of the derivative of the mass quadrupole."""
    x,y = np.moveaxis(r,-1,0)
    a,b,z = np.moveaxis(fifth,-1,0)
    return -np.stack((x*(a+z/sqrt(3))+y*b,x*b+y*(z/sqrt(3)-a)),axis=-1)


def state(e,t):
    E = np.array(t,dtype=float)
    for _ in range(12):
        E -= (E-e*np.sin(E)-t)/(1-e*np.cos(E))
    if np.max(abs(E-e*np.sin(E)-t))>2.e-12:
        raise ArithmeticError("Kepler solve")
    c,s,k = np.cos(E),np.sin(E),sqrt(1-e*e)
    return np.stack((c-e,k*s),axis=-1),np.stack((-s,k*c),axis=-1)/(1-e*c)[...,None]


def reference(e):
    k = sqrt(1-e*e)
    return (16*(1+73*e*e/24+37*e**4/96)/k**7,
            16*(1+7*e*e/8)/k**4,-152/3*e*(1+121*e*e/304)/k**5)


def spectral(r,e,d,angle,kind):
    """Independent orbital current and signed harmonics, including n < 0."""
    k = sqrt(1-e*e)
    z = r[:,0]+1j*r[:,1]
    bearing = z/abs(z)
    p = 1+e*bearing.real
    radial = -e*bearing.imag*p**2
    shear = bearing**2*(radial-4j*p**3)/k**5
    axial = radial/(sqrt(3)*k**5)
    n = len(z)
    modes = np.fft.fftfreq(n,1/n)
    def power(x,spin):
        amp = np.fft.fft(x)/n
        if kind not in ("direct","flight"):
            amp *= (1+np.exp(1j*(spin-d*modes)))/2
        return abs(amp)**2
    w = power(shear,angle)
    axial_power = power(axial,0).sum()
    energy = w.sum()+axial_power
    angular = 2*(w[1:]/modes[1:]).sum()
    return energy,angular,w[modes<0].sum()/energy,axial_power/energy


def evaluate(e,lag,kind,n):
    if not 0<=e<1 or kind not in KINDS or not lag>=0 or n<64:
        raise ValueError("unphysical history")
    t = (np.arange(n)+.5)*(tau/n)
    angle = dict(stored=2,receiver=2,reverse=-2).get(kind,0)*lag
    r,v = state(e,t)
    q,p,b,u,y,z = jets(r,v)
    if kind=="direct":
        old = (b,u,y,z)
    else:
        old = tuple(rotate(h,angle) for h in jets(*state(e,t-lag))[2:])
    prev,w,_,_ = old
    if kind=="flight":
        B,V = prev,w
    else:
        B,V = (b+prev)/2,(u+w)/2
    if kind in ("flight","direct","receiver"):
        a,h,f = u,y,z
    else:
        a,h,f = V,(y+old[2])/2,(z+old[3])/2
    acc = force(r,f)
    work = dot(v,acc)
    torque = r[:,0]*acc[:,1]-r[:,1]*acc[:,0]
    # Derivatives of the two reversible near-field terms.
    near_e = dot(p,f)-dot(u,a)
    near_j = dot(generator(q),f)-dot(generator(b),a)
    current_e = dot(V,V)
    current_j = dot(generator(B),V)
    factor = 1. if kind=="flight" else .25
    line_e = factor*(dot(u,u)-dot(w,w))
    line_j = factor*(dot(generator(b),u)-dot(generator(prev),w))
    end = (dot(generator(u),prev)+dot(generator(b),w))/4
    if kind!="flight":
        line_j += end
    W,J,_ = reference(e)
    P,L = -work.mean(),-torque.mean()
    pw,jw,neg,axial = spectral(r,e,lag,angle,kind)
    k = sqrt(1-e*e)
    de = k*k*(L/k-P)/e if e else 0.
    dex = np.mean(k*acc[:,1]+v[:,1]*torque)
    dey = np.mean(-k*acc[:,0]-v[:,0]*torque)
    err = max(abs(P-pw)/W,abs(L-jw)/J,abs(P-current_e.mean())/W,abs(L-current_j.mean())/J,
              max(abs(work+near_e+line_e+current_e))/W,max(abs(torque+near_j+line_j+current_j))/J)
    return {k:float(x) for k,x in dict(work_ratio=P/W,torque_ratio=L/J,
           wave_ratio=pw/W,angular_ratio=jw/J,de=de,de_vector=dex,de_y=dey,
           closure=err,negative_fraction=neg,axial_fraction=axial,
           mean_store_change=line_e.mean()/W,peak_angular_endpoint_rate=max(abs(end))/J,
           radial_only_error=abs(de-P/W*reference(e)[2])).items()}
