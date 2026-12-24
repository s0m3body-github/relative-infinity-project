"""Angular current and odd waves of one frozen star, with an independent potential check."""
from pathlib import Path
import sys
import numpy as np
from rip_queue.data import sha
from rip_queue.science import evidence, verdict
from ..dynamics import spin as x

OUT = 60.
OMEGA = np.linspace(.04,.8,20)
SHIFT = 1.e-5
FACTORS = dict(soft=.75,same=1.,stiff=1.25)
MASSES = ("1.3375","1.51","1.90")
GRID = dict(star=[name+"-"+mass for name in x.t.ARCHIVE for mass in MASSES
                  if x.t.ARCHIVE[name]["count"]["upper"]["mass"]>float(mass)],
            axis=list(x.m.AXES),ell=["2","3","4"],cells=["512","2048","8192"])


def archive():
    return dict(**x.archive(),axial=sha(Path(__file__)))


def flat(n):
    edges = np.linspace(.4*OUT/n,OUT,n+1)
    r = (edges[1:]+edges[:-1])/2
    return dict(r0=edges[0],F0=1.,F1=1.,dy=np.diff(edges),r=r,f2=np.ones(n),
                mass=np.zeros(n),stress=np.zeros(n))


def mesh(star,axis,n):
    # All lengths and wave periods in units of exterior mass. The original
    # centre-density units absorb 4 pi in the energy and pressure.
    m = star["radius"]*(1-star["surface"]**2)/2
    z = np.linspace(.4/n,1,2*n+1)
    if axis=="areal":
        z = z*(1.55-.55*z)
    r,mu = star["fields"](z)/m
    h = star["H"]*(1-z*z)
    f = star["surface"]*np.exp(-h)
    F = f*np.sqrt(1-2*mu/r)
    half = slice(1,None,2)
    ec = star["gas"].at(star["H"])[0]
    stress = np.array([e-p for e,p,_ in map(star["gas"].at,h[half])])*m*m/ec
    tail = np.linspace(r[-1],OUT,3*n+1)
    mid = (tail[1:]+tail[:-1])/2
    if not (np.all(np.diff(r)>0) and r[-1]<OUT and abs(mu[-1]-1)<1.e-10):
        raise ArithmeticError("invalid wave grid")
    return dict(r0=r[0],F0=F[0],F1=1-2/OUT,dy=np.r_[np.diff(r[::2])/F[half],
                np.diff(tail)/(1-2/mid)],r=np.r_[r[half],mid],f2=np.r_[f[half]**2,1-2/mid],
                mass=np.r_[mu[half],np.ones(3*n)],stress=np.r_[stress,np.zeros(3*n)])


def propagate(mesh,l,k,mode):
    if l<2 or mode not in ("link","potential","vacuum"):
        raise ValueError("two radiative variables require l >= 2")
    r0,F0,F1,dy,r,f2,m,stress = (mesh[t] for t in
        ("r0","F0","F1","dy","r","f2","mass","stress"))
    # Advance either (Q, Q_y/r^2) or (Psi, Psi_y). Never use a density,
    # mass or pressure term in the link potential.
    link = mode=="link"
    if link:
        V = (l-1)*(l+2)*f2/r**2
    else:
        V = f2*((l*(l+1)-6*m/r)/r**2+(stress if mode=="potential" else 0.))
    u = np.ones_like(k)
    v = u*(F0*(l+2)/r0**3 if link else F0*(l+1)/r0)
    worst = 0.
    # Exact constant-cell transfer. Signed k distinguishes the reversed drive.
    for i in range(0,len(r),256):
        sl = slice(i,i+256)
        step = dy[sl,None]
        c = V[sl,None]-k[None,:]**2
        t = step*np.sqrt(abs(c))
        a = np.where(c>0,np.cosh(t),np.cos(t))
        b = np.where(c>0,np.sinh(t),np.sin(t))*step/np.where(t>0,t,1.)
        b = np.where(t==0,step,b)
        gain = r[sl,None]**2 if link else 1.
        upper,lower = b*gain,b*c/gain
        worst = max(worst,float(np.max(abs(a*a-upper*lower-1))))
        for aa,ab,ba in zip(a,upper,lower,strict=True):
            u,v = aa*u+ab*v,ba*u+aa*v
    if link:
        u,v = u/OUT,OUT*v-F1*u/OUT**2
    result = (1j*k*u+v)/(1j*k*u-v)
    if not np.all(np.isfinite(result)):
        raise ArithmeticError("lost phase")
    return result,worst


def solve(grid,l):
    # Matched finite-radius ingoing / outgoing characteristics at r = 60 M.
    k = np.concatenate([OMEGA,OMEGA-SHIFT,OMEGA+SHIFT,OMEGA-SHIFT/2,OMEGA+SHIFT/2])
    variant = np.concatenate([k,-OMEGA,OMEGA*np.sqrt(.75),OMEGA*np.sqrt(1.25)])
    z,d1 = propagate(grid,l,variant,"link")
    ref,d2 = propagate(grid,l,k,"potential")
    bare,d3 = propagate(grid,l,OMEGA,"vacuum")
    same,lo,hi,lo2,hi2,reverse,soft,stiff = np.split(z,8)
    base,_,_,left,right = np.split(ref,5)
    delay = np.angle(hi2*lo2.conj())/SHIFT
    check = np.angle(hi*lo.conj())/(2*SHIFT)
    conventional = np.angle(right*left.conj())/SHIFT
    return dict(phase=np.angle(same).tolist(),reference=np.angle(base).tolist(),
                delay=delay.tolist(),reference_delay=conventional.tolist(),
                delay_error=float(max(abs(delay-check))),det=max(d1,d2,d3),
                reverse=float(max(abs(reverse-same.conj()))),
                difference=np.angle(same*base.conj()).tolist(),
                without_source=np.angle(bare*base.conj()).tolist(),
                soft=np.angle(soft*same.conj()).tolist(),stiff=np.angle(stiff*same.conj()).tolist())


def rings(star,axis,n):
    z = np.linspace(0.,1.,2*n+1)
    if axis=="areal":
        z = z*(1.55-.55*z)
    r,m = star["fields"](z)
    m[0] = 0.
    h = star["H"]*(1-z*z)
    f = star["surface"]*np.exp(-h)
    g = np.sqrt(1-2*m/r)
    cell = slice(1,None,2)
    a = r[cell]
    stress = np.array([1+p/e for e,p,_ in map(star["gas"].at,h[cell])])
    weight = 2/3*a*a*stress*np.diff(m[::2])/(f[cell]*g[cell])
    link = 2*f[2::2]/g[2::2]*(a**-3-np.r_[a[1:]**-3,0.])
    if np.min(weight)<=0 or np.min(link)<=0:
        raise ArithmeticError("nonpositive angular work")
    return weight,link


def rotate(star,axis,n,A):
    weight,link = rings(star,axis,n)
    omega = np.ones_like(A,dtype=float)
    J = np.zeros_like(omega)
    work = np.zeros_like(J)
    for I,L in zip(weight,link,strict=True):
        J += I*omega
        work += I*omega*omega+L*J*J/A
        omega += L*J/A
    return star["factor"]*J/omega,1-1/omega,abs(work/(omega*J)-1)


def rotation(star,axis,n):
    results = rotate(star,axis,n,np.array(list(FACTORS.values())))
    return {key:dict(inertia=float(v),shift=float(w),error=float(e)) for key,(v,w,e) in
            zip(FACTORS,zip(*results,strict=True),strict=True)}


def run(star,axis,ell,cells):
    name,mass = star.split("-")
    row = x.interior(name,axis,float(mass))
    n = int(cells)
    return dict(parameters=dict(star=star,axis=axis,ell=ell,cells=cells),inputs=archive(),
                state={k:row[k] for k in ("km","mass","surface","old_radius_error",
                       "orbit_mass_error","reference")},
                wave=solve(mesh(row,axis,n),int(ell)),
                drag=rotation(row,axis,n) if ell=="2" else None)


if __name__=="__main__":
    evidence("reading",run(*sys.argv[1:]))
    verdict("diagnostic")
