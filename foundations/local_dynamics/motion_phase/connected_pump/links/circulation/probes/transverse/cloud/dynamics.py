"""Open axial box, periodic transverse cell and a thermal initial cloud.

The local shift uses the discrete sine operator's odd reflection at both walls.
The transverse coordinate is Fourier transformed, so the diagonal fringe links
adjacent transverse harmonics. The reference alternates coordinate and kinetic kicks.
"""
from types import SimpleNamespace
import numpy as np
from numba import njit
from scipy import fft, sparse
from scipy.sparse.linalg import eigsh
from .. import model


def grid(n,h,r,p,k,trap,s,l,*,xdepth=35.,offset=None):
    if 2*p>=h or 2*p>=n:
        raise ValueError("unresolved kinetic stencil")
    z=np.arange(1-r*n,r*n)/n
    x=np.arange(h)/h
    # A full box frequency j has phase pi*j/(r*n) at the next axial point.
    a=np.pi*np.arange(1,r*n*2)/(2*r*n)
    j=np.arange(1,p+1)[:,None]
    tz=(n/np.pi)**2*(model.weights(p)@(1-np.cos(j*a)))
    tx,vx=model.free(h,k,False,p)
    d=np.eye(h)
    X=np.diag(tx-xdepth/2)-xdepth/4*(np.roll(d,1,axis=0)+np.roll(d,-1,axis=0))
    mode=np.linalg.eigh(X)[1][:,0]
    eta=mode@np.roll(mode,1)
    if offset is None:
        offset=(s+l+xdepth)/2
    # In position space a uniform energy reference adds only a common phase to the wave.
    base=(np.pi*trap*z/2)**2-s*np.cos(2*np.pi*z)**2+offset-(xdepth+l)*.5
    coeff=-.5*(n/np.pi)**2*model.weights(p)
    g=SimpleNamespace(n=n,h=h,p=p,r=r,k=k,s=s,l=l,X=xdepth,base=base,z=z,x=x,tx=tx,
                      vx=vx,kin=tz[:,None]+tx,offset=offset,mode=mode,eta=float(eta),
                      coeff=coeff,diag=base[:,None]+tx-2*coeff.sum(),
                      link=-l/4*np.exp(2j*np.pi*z),wall=2*r*n)
    g.bound=float(max(abs(g.kin.max()+base.max()+(xdepth+l)/2),abs(base.min()-(xdepth+l)/2)))
    return g


def potential(g,f):
    return (g.base[:,None]-g.X/2*np.cos(2*np.pi*g.x)
            -g.l/2*np.cos(2*np.pi*(g.z[:,None]-g.x-f)))


def operator(g,f=0.):
    N=len(g.z)
    row=np.arange(1,N+1)
    i,j,w=[],[],[]
    for m,c in enumerate(g.coeff,1):
        for dx in (m,-m):
            u=row+dx
            v=np.where(u>g.wall,2*g.wall-u,abs(u))
            take=(v!=0)&(v!=g.wall)
            i.extend(row[take]-1)
            j.extend(v[take]-1)
            w.extend(np.where(u==v,c,-c)[take])
    axial=sparse.csr_matrix((w,(i,j)),shape=(N,N))
    side=sparse.diags(g.link*np.exp(-2j*np.pi*f)-g.X/4)
    B=sparse.kron(side,np.roll(np.eye(g.h),-1,axis=0),format="csr")
    return (sparse.diags(g.diag.ravel())+sparse.kron(axial,sparse.eye(g.h))+B+B.getH()).tocsc()


def prepare(g,keep,count):
    H=operator(g)
    rng=np.random.default_rng(20261219)
    lower=g.offset-g.X-g.s-g.l
    vals,states=eigsh(H,k=count,sigma=lower-1.,which="LM",tol=2.e-11,v0=rng.normal(size=H.shape[0]))
    order=np.argsort(vals)
    E=vals[order]
    U=states[:,order[:keep]]
    residue=float(np.max(np.linalg.norm(H@U-U*E[:keep],axis=0)))
    # Orthogonalize degenerate pairs. Each sector uses the same deterministic solve.
    U=np.linalg.qr(U,mode="reduced")[0]
    after=float(np.max(np.linalg.norm(H@U-U*E[:keep],axis=0)))
    if max(residue,after)>2.e-7:
        raise ArithmeticError("initial states underresolved")
    return E,U.reshape(len(g.z),g.h,keep),dict(residual=max(residue,after),eta=g.eta,
               dimension=H.shape[0],lowest=float(E[0]),last=float(E[-1]),bound=g.bound)


@njit
def _advance(a,b,diag,links,X,coeff,dt,phase):
    N,h,width=a.shape
    p=len(coeff)
    wall=N+1
    for f in phase:
        for i in range(N):
            v=links[i]*f-X/4
            for j in range(h):
                left=h-1 if j==0 else j-1
                right=0 if j+1==h else j+1
                for m in range(width):
                    op=diag[i,j]*b[i,j,m]+v*b[i,right,m]+v.conjugate()*b[i,left,m]
                    if p<=i<N-p:
                        for k in range(p):
                            op+=coeff[k]*(b[i-1-k,j,m]+b[i+1+k,j,m])
                    else:
                        for k in range(p):
                            lo=i-k
                            hi=i+k+2
                            if lo>0:
                                op+=coeff[k]*b[lo-1,j,m]
                            elif lo<0:
                                op-=coeff[k]*b[-lo-1,j,m]
                            if hi<wall:
                                op+=coeff[k]*b[hi-1,j,m]
                            elif hi>wall:
                                op-=coeff[k]*b[2*wall-hi-1,j,m]
                    a[i,j,m]-=2j*dt*op
        a,b=b,a


def segment(g,a,b,dt,f):
    _advance(a,b,g.diag,g.link,g.X,g.coeff,dt,np.exp(-2j*np.pi*f))


def evolve(g,e,u,duration,ends,law,rate,sign=1,*,locked=None,capture=False,
           initial_pair=None,keep_pair=False):
    if law not in ("wave","local") or ends[0]<=0 or np.min(np.diff([0.,*ends]))<=0:
        raise ValueError("drive")
    local=law=="local"
    clock=duration*model.pump.RATE
    # Place all frames at the nearest even update on one constant step.
    resolution=(clock*g.bound/rate if local else duration*rate)
    steps=40*int(np.ceil(resolution/40))
    if locked is not None:
        if locked<steps or locked%40:
            raise ValueError("locked clock exceeds the requested step")
        steps=locked
    states=[]
    dt=clock/steps
    if not local and (initial_pair is not None or keep_pair):
        raise ValueError("two time levels only apply to the local recurrence")
    if local and initial_pair is not None:
        # A continuation carries both time levels, without a new eigenstate start.
        if len(initial_pair)!=2 or any(v.shape!=u.shape for v in initial_pair):
            raise ValueError("unexpected local state")
        a,b=(v.copy(order="C") for v in initial_pair)
    elif local:
        phi=np.arcsin(dt*e)
        b=np.ascontiguousarray(u*(np.exp(-.5j*phi)/np.sqrt(np.cos(phi))))
        a=np.ascontiguousarray(u*(np.exp(.5j*phi)/np.sqrt(np.cos(phi))))
    else:
        kinetic=np.exp(-1j*dt*g.kin)[:,:,None]
        state=fft.ifft(u,axis=1,norm="ortho")
        static=np.exp(-.5j*dt*(g.base[:,None]-g.X/2*np.cos(2*np.pi*g.x)))
        angle=2*np.pi*(np.arange(g.n)[:,None]/g.n-g.x)
        c,s=np.cos(angle),np.sin(angle)
        ids=np.arange(1,g.wall)%g.n
    density,side,centres,phase=[],[],[],[]
    err=0.
    prev=0
    for end in [0.,*ends]:
        stop=2*int(np.rint(end*steps/2))
        if end>0 and stop<=prev:
            raise ValueError("unresolved exposure")
        f=sign*(np.arange(prev,stop)+.5)/steps
        if local:
            segment(g,a,b,dt,f)
            image=.5*(abs(a)**2+abs(b)**2)
            action=(a.conj()*b).real.sum(axis=1)
            psi=.5*(a+b)
        else:
            for t in f:
                half=static*np.exp((.25j*dt*g.l)*(c*np.cos(2*np.pi*t)+s*np.sin(2*np.pi*t)))[ids]
                w=fft.fft(state*half[:,:,None],axis=1,norm="ortho")
                w=fft.dst(w,type=1,axis=0,norm="ortho",overwrite_x=True)
                w*=kinetic
                w=fft.idst(w,type=1,axis=0,norm="ortho",overwrite_x=True)
                state=fft.ifft(w,axis=1,norm="ortho",overwrite_x=True)*half[:,:,None]
            psi=fft.fft(state,axis=1,norm="ortho")
            image=abs(psi)**2
            action=image.sum(axis=1)
        if capture:
            states.append(psi.copy())
        err=max(err,float(np.max(abs(action.sum(0)-1))))
        density.append(image.sum(1))
        centres.append(g.z@action)
        pop=np.sum(abs(np.einsum("ijk,j->ik",psi,g.mode))**2,axis=0)
        side.append(1-pop/np.sum(abs(psi)**2,axis=(0,1)))
        phase.append(stop/steps)
        prev=stop
    if err>1.e-6 or not np.isfinite(density).all():
        raise ArithmeticError("occupation")
    return dict(**(dict(states=np.stack(states)) if capture else {}),
                **(dict(pair=(a,b)) if keep_pair else {}),
                density=np.array(density),side=np.array(side),centres=np.array(centres),
                error=err,phase=phase,steps=steps)
