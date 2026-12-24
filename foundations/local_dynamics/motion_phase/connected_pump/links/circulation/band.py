"""One-cycle evolution and transported distance operator in a truncated plane-wave basis."""
import sys
import unittest
import numpy as np
from rip_queue.science import evidence, verdict
from ... import pump
from .. import spectral,protocol
from . import grid
from .grid import nodes

GRIDS={"main":(9,16384),"order":(11,16384),"time":(9,32768),"joint":(11,32768),
       "short":(7,16384)}
PLANS={"populations":(grid.TARGETS,("main",),96),
       "refine":(grid.TARGETS,("short","time","order","joint"),24),
       "controls":(grid.CONTROLS,("main",),12)}
WIDTH=16


def adj(x):
    return x.conj().swapaxes(-2,-1)


def concatenate(U,D):
    # For A then B, the distance is D_A + A* D_B A in the input basis.
    while len(U)>1:
        if len(U)%2:
            raise ValueError("dyadic segments required")
        a=U[::2]
        D=D[::2]+adj(a)@(D[1::2]@a)
        U=U[1::2]@a
    return U[0],D[0]


def cycle(tag,ms,k,L,steps,*,origin=0.):
    if origin and tag!="fast":
        raise ValueError("phase offset requires the linear speed protocol")
    dt=ms*pump.RATE/(2*steps)
    dim=2*L+1
    state=np.eye(dim,dtype=complex)
    distance=np.zeros_like(state)
    offset=np.sqrt(3)/6
    alpha=.5+np.sqrt(3)/3
    # Limit the working set independently of the full number of steps.
    batch=min(steps & -steps,256)
    for start in range(0,steps,batch):
        t=np.arange(start,start+batch)+.5
        a,vel=spectral.matrix(tag,(t-offset)/steps+origin,k,L)
        b,_=spectral.matrix(tag,(t+offset)/steps+origin,k,L)
        H=np.empty((2*batch,dim,dim),complex)
        H[::2]=alpha*a+(1-alpha)*b
        H[1::2]=alpha*b+(1-alpha)*a
        e,v=np.linalg.eigh(H)
        w=np.exp(-.5j*dt*(e-e[:,:1]))
        rot=w[:,:,None]*adj(v)
        velocity=adj(v)@(vel[None,:,None]*v)
        velocity*=dt*np.sinc(dt/(2*np.pi)*(e[:,:,None]-e[:,None,:]))
        U,D=concatenate(v@(w[:,:,None]*rot),adj(rot)@(velocity@rot))
        distance+=adj(state)@D@state
        state=U@state
    return state,distance


def trace(z,U,D,count):
    # The unmodified arm is coherent through the whole run. The two
    # interventions act only at a cycle boundary and preserve the position offset.
    mean=lambda x:float(x.real)
    rho=np.outer(z,z.conj())
    P=rho.copy()
    Q=np.eye(len(z))-P
    psi=z.copy()
    ground=mean(np.vdot(z,D@z))
    rows=[]
    for j in range(count):
        a=P@psi
        b=Q@psi
        g=mean(np.vdot(a,D@a))
        e=mean(np.vdot(b,D@b))
        c=2*mean(np.vdot(a,D@b))
        current=mean(np.vdot(psi,D@psi))
        incoherent=mean(np.trace(D@rho))
        psi=U@psi
        tmp=U@rho@adj(U)
        rho=P@tmp@P+Q@tmp@Q
        rows.append((current,incoherent,ground,g,e,c,1-abs(np.vdot(z,psi))**2))
    arr=np.array(rows).T
    if max(abs(arr[0]-arr[3:6].sum(axis=0)))>1.e-8 or abs(np.trace(rho)-1)>2.e-8:
        raise ArithmeticError("current accounting")
    arr[:3]=np.cumsum(arr[:3],axis=1)
    return arr


def block(tag,ms,count,L,steps,ks):
    values=[]
    error=hermitian=0.
    for k in ks:
        z=np.linalg.eigh(spectral.matrix(tag,np.array([0.]),k,L)[0][0])[1][:,0]
        U,D=cycle(tag,ms,k,L,steps)
        error=max(error,float(np.linalg.norm(adj(U)@U-np.eye(len(z)))))
        hermitian=max(hermitian,float(np.max(abs(D-adj(D)))))
        values.append(trace(z,U,D,count))
    if error>2.e-8 or hermitian>1.e-7:
        raise ArithmeticError("one-cycle operator")
    keys=("position","dephase","reset","ground_current","excited_current","interference","excited")
    return dict(zip(keys,np.array(values).transpose(1,0,2)),unitary_error=error,hermitian_error=hermitian)


def checks():
    from . import test_band
    tests=unittest.defaultTestLoader.loadTestsFromModule(test_band)
    if not unittest.TextTestRunner().run(tests).wasSuccessful():
        raise AssertionError("cycle controls")


if __name__=="__main__":
    mode,*args=sys.argv[1:]
    if mode=="pilot":
        checks()
        values=block("turn30",100.,5,9,16384,nodes(2))
        evidence("pilot",{k:v.tolist() if isinstance(v,np.ndarray) else v for k,v in values.items()})
    else:
        if mode=="score":
            mode=args.pop(0)
            checks()
            evidence("summary",grid.collect("drift-"+mode,*PLANS[mode],WIDTH))
        else:
            path,setting,part=args
            paths,settings,parts=PLANS[mode]
            if path not in paths or setting not in settings:
                raise ValueError("drive")
            tag,ms,count=protocol.setting(path)
            L,n=GRIDS[setting]
            steps=max(n//16,4*round(n*ms/400))
            evidence("sector",grid.packet(path,setting,int(part),parts,WIDTH,
                        lambda ks:block(tag,ms,count,L,steps,ks)))
    verdict("diagnostic")
