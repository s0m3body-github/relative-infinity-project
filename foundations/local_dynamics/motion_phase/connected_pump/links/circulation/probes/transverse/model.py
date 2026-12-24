"""One occupied Bloch state in the measured diagonal lattice, in recoil units.

Use a unitary Fourier transform of the local finite-range update. The
comparison propagator instead alternates position and momentum evolution.
"""
from math import factorial
import numpy as np
from scipy import fft
from scipy.linalg import eigh
from numba import njit
from ..... import pump


def weights(radius):
    return np.array([4*(-1)**(j+1)*factorial(radius)**2/
                     (j*j*factorial(radius-j)*factorial(radius+j))
                     for j in range(1,radius+1)])


def free(n,k,continuum,radius=1):
    a = 2*np.pi*np.fft.fftfreq(n)+k/n
    if continuum:
        return (n*a/np.pi)**2, 2*n*a/np.pi**2
    if radius>1:
        if 2*radius>=n:
            raise ValueError("aliased links")
        j=np.arange(1,radius+1)[:,None]
        w=weights(radius)
        return (n/np.pi)**2*(w@(1-np.cos(j*a))),n/np.pi**2*(w@(j*np.sin(j*a)))
    return 4*(n/np.pi)**2*np.sin(a/2)**2, 2*n*np.sin(a)/np.pi**2


def setup(n,h,k,r,geom,s,l,continuum,offset,radius=1):
    depth = {"stiff":70.,"soft":17.5}.get(geom,35.)
    tx,vx = free(h,r,continuum,radius)
    eye = np.eye(h)
    X = np.diag(tx-depth/2)-depth/4*(np.roll(eye,1,0)+np.roll(eye,-1,0))
    x0 = eigh(X)[1][:,0]
    eta = float(x0@np.roll(x0,1))
    if geom in ("projected","bare"):
        if geom=="projected":
            offset -= l*(1-eta)/2
            l *= eta
        h,depth,tx,vx,x0 = 1,0.,np.zeros(1),np.zeros(1),np.ones(1)
    if geom=="compensated":
        l /= eta
    slope = 0 if geom in ("axial","projected","bare") else -1
    t,vz = free(n,k,continuum,radius)
    kin = (t[:,None]+tx).ravel()
    z,x = np.arange(n)[:,None]/n,np.arange(h)/h
    static = offset-s*np.cos(2*np.pi*z)**2-depth*np.cos(np.pi*x)**2-l/2
    moving = -.5*l*np.exp(2j*np.pi*(z+slope*x))
    idx = np.arange(n*h).reshape(n,h)
    links = np.stack([np.roll(idx,step,axis=(0,1)).ravel()
                      for step in ((2,0),(-2,0),(0,1),(0,-1),(1,slope),(-1,-slope))],axis=1)
    return dict(n=n,h=h,kin=kin,vz=np.repeat(vz,h),vx=np.tile(vx,n),static=static,
                moving=moving,x0=x0,links=links,s=s,l=l,depth=depth,eta=eta,
                const=offset-(s+depth+l)/2)


def matrix(g,f):
    H = np.diag(g["kin"]+g["const"]).astype(complex)
    c = -.25*g["l"]*np.exp(-2j*np.pi*f)
    for indices,w in zip(g["links"].T,[-g["s"]/4]*2+[-g["depth"]/4]*2+[c,c.conjugate()]):
        H[np.arange(len(H)),indices] += w
    return H


@njit
def steps(a,b,diag,links,vs,vx,drive,dt,zspeed,xspeed,prior):
    z=x=work=0.
    for c in drive:
        change=c-prior
        for j in range(len(b)):
            left=b[links[j,4]]
            right=b[links[j,5]]
            op=diag[j]*b[j]+vs*(b[links[j,0]]+b[links[j,1]])+vx*(b[links[j,2]]+b[links[j,3]])
            work+=(a[j].conjugate()*(change*left+change.conjugate()*right)).real
            a[j] -= 2j*dt*(op+c*left+c.conjugate()*right)
            d=b[j].real*b[j].real+b[j].imag*b[j].imag
            z+=zspeed[j]*d
            x+=xspeed[j]*d
        a,b=b,a
        prior=c
    return dt*z,dt*x,work


def transverse(g,u):
    return float(1-np.linalg.norm(u.reshape(g["n"],g["h"])@g["x0"])**2/np.vdot(u,u).real)


def local(g,e,u,ms,cycles,limit,sign):
    bound=max(abs(g["const"]),abs(g["kin"].max()+g["const"]))+(g["s"]+g["l"]+g["depth"])/2
    count=8*int(np.ceil(ms*pump.RATE*bound/(8*limit)))
    dt=ms*pump.RATE/count
    phi=np.arcsin(dt*e)
    a=u*np.exp(.5j*phi)/np.sqrt(np.cos(phi))
    b=u*np.exp(-.5j*phi)/np.sqrt(np.cos(phi))
    drive=-.25*g["l"]*np.exp(-2j*np.pi*sign*(np.arange(count)+.5)/count)
    start=-.25*g["l"]
    prior=start
    work=err=norm=0.
    z=x=0.
    pos,exc,side=[],[],[]
    H=matrix(g,0.)
    for i in range(cycles):
        for chunk in np.split(drive,4):
            # Each quarter contains an even number of local steps.
            dz,dx,dw=steps(a,b,g["kin"]+g["const"],g["links"],-g["s"]/4,-g["depth"]/4,
                           chunk,dt,g["vz"],g["vx"],prior)
            prior=chunk[-1]
            z+=dz
            x+=dx
            work+=dw
            side.append(transverse(g,(a+b)*.5))
        change=start-prior
        work+=np.vdot(a,change*b[g["links"][:,4]]+change.conjugate()*b[g["links"][:,5]]).real
        prior=start
        err=max(err,abs(np.vdot(a,H@b).real-e-work))
        norm=max(norm,abs(np.vdot(a,b).real-1))
        v=.5*(a+b)
        exc.append(1-abs(np.vdot(u,v))**2/np.vdot(v,v).real)
        pos.append([z,x])
    return dict(position=pos,side=side,excited=exc,work=work,energy_error=err,
                norm_error=norm,count=count),v


def wave(g,e,u,ms,cycles,rate,sign):
    count=4*int(np.ceil(ms*rate/4))
    dt=ms*pump.RATE/count
    n,h=g["n"],g["h"]
    kinetic=np.exp(-1j*dt*g["kin"]).reshape(n,h)
    q=fft.ifft2(u.reshape(n,h),norm="ortho")
    phase=np.exp(-2j*np.pi*sign*(np.arange(count)+.5)/count)
    start=g["static"]+g["moving"].real
    prior=start
    z=x=work=err=norm=0.
    H=matrix(g,0.)
    pos,exc,side=[],[],[]
    for i in range(cycles):
        for chunk in np.split(phase,4):
            for f in chunk:
                pot=g["static"]+(f*g["moving"]).real
                work+=np.sum((pot-prior)*(q.real*q.real+q.imag*q.imag))
                prior=pot
                half=np.exp((-.5j*dt)*pot)
                b=fft.fft2(q*half,norm="ortho")
                density=(b.real*b.real+b.imag*b.imag).ravel()
                z+=dt*(density@g["vz"])
                x+=dt*(density@g["vx"])
                q=fft.ifft2(b*kinetic,norm="ortho")*half
            v=fft.fft2(q,norm="ortho").ravel()
            side.append(transverse(g,v))
        work+=np.sum((start-prior)*abs(q)**2)
        prior=start
        err=max(err,abs(np.vdot(v,H@v).real-e-work))
        norm=max(norm,abs(np.vdot(v,v).real-1))
        pos.append([z,x])
        exc.append(1-abs(np.vdot(u,v))**2)
    return dict(position=pos,side=side,excited=exc,work=work,energy_error=err,
                norm_error=norm,count=count),v


def evolve(n,h,k,r,geom,s,l,ms,cycles,per,limit,sign,offset,law,radius=1):
    g=setup(n,h,k,r,geom,s,l,law=="spectral",offset,radius)
    E,U=eigh(matrix(g,0.),subset_by_index=[0,1],driver="evr")
    u=np.ascontiguousarray(U[:,0])
    out=dict(eta=g["eta"],start_side=transverse(g,u),initial_gap=E[1]-E[0],
             quarter_gap=float(np.diff(eigh(matrix(g,.25),eigvals_only=True,subset_by_index=[0,1]))[0]))
    if law in ("matched","spectral","wave"):
        out["wave"],w=wave(g,E[0],u,ms,cycles,per,sign)
    if law in ("matched","local"):
        out["local"],a=local(g,E[0],u,ms,cycles,limit,sign)
    if law=="matched":
        out["map_error"]=np.linalg.norm(w-a*np.exp(-1j*np.angle(np.vdot(w,a))))
    for m in ("wave","local"):
        if m in out and (out[m]["norm_error"]>1.e-7 or not np.isfinite(out[m]["position"]).all()):
            raise ArithmeticError("lost population")
    return out
