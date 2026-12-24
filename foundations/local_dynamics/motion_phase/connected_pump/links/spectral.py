"""Independent continuum benchmark. Truncate plane waves and integrate mean velocity."""
import sys
import unittest
import numpy as np
from rip_queue.science import evidence, verdict
from .. import pump
from . import protocol as p

# Half-width in reciprocal space, momenta, steps for 100 ms and integration rule.
GRIDS={"initial":(7,12,4096,"gauss"),"base":(7,12,8192,"gauss"),
       "time":(7,12,16384,"gauss"),"deep":(7,12,32768,"gauss"),
       "space":(10,12,16384,"gauss"),"momentum":(7,24,16384,"gauss"),
       "wide":(9,24,32768,"gauss"),"midpoint":(7,12,32768,"mid")}


def matrix(tag,s,k,L):
    short,long,phi=pump.schedule(tag,s)
    q=2*np.arange(-L,L+1)+k/np.pi
    v=2*q/np.pi
    H=np.zeros((len(s),len(q),len(q)),complex)
    i=np.arange(len(q))
    H[:,i,i]=q**2-(short+long[:,None])/2
    for order,z in ((1,-long[:,None]*np.exp(-2j*phi[:,None])/4),(2,-short/4)):
        j=i[order:]
        H[:,j,j-order]=z
        H[:,j-order,j]=np.conjugate(z)
    return H,v


def slices(tag,k,L,steps,method):
    t=(np.arange(steps)+.5)/steps
    if method=="mid":
        return matrix(tag,t,k,L)
    if method!="gauss":
        raise ValueError(method)
    offset=np.sqrt(3)/(6*steps)
    a=.5+np.sqrt(3)/3
    H=np.empty((2*steps,2*L+1,2*L+1),complex)
    for i in range(0,steps,512):
        j=min(i+512,steps)
        A,v=matrix(tag,t[i:j]-offset,k,L)
        B,_=matrix(tag,t[i:j]+offset,k,L)
        H[2*i:2*j:2]=a*A+(1-a)*B
        H[2*i+1:2*j:2]=a*B+(1-a)*A
    return H,v


def solve(tag,ms,cycles,L,nk,steps,method):
    if steps%4 or steps<=0 or nk<2 or L<2:
        raise ValueError("protocol")
    pos=np.zeros(cycles)
    excitation=np.zeros(cycles)
    error=edge=0.
    for k in pump.phases(nk):
        initial=np.linalg.eigh(matrix(tag,np.array([0.]),k,L)[0][0])[1][:,0]
        H,vel=slices(tag,k,L,steps,method)
        dt=ms*pump.RATE/len(H)
        E,U=np.linalg.eigh(H)
        del H
        # The derivative with respect to k is diagonal before rotation. Integrate
        # each off-diagonal phase analytically, including exactly degenerate terms.
        phase=np.exp(-.5j*dt*(E-E[:,:1]))
        D=np.empty_like(U)
        for start in range(0,len(E),512):
            i=slice(start,start+512)
            D[i]=(U[i].conj().transpose(0,2,1)@(vel[None,:,None]*U[i]))*dt
            D[i]*=np.sinc(dt/(2*np.pi)*(E[i,:,None]-E[i,None,:]))
        z=initial
        disp=0.
        for c in range(cycles):
            for w,u,d in zip(phase,U,D):
                half=(u.conj().T@z)*w
                disp+=np.vdot(half,d@half).real
                z=u@(w*half)
            pos[c]+=disp/nk
            excitation[c]+=(1-abs(np.vdot(initial,z))**2)/nk
            edge=max(edge,float(abs(z[0])**2+abs(z[-1])**2))
            error=max(error,float(abs(np.vdot(z,z)-1)))
        # The final slice views would otherwise retain both previous arrays.
        del u,d,w,U,D,E,phase
    if error>2e-8 or not np.isfinite(pos).all():
        raise ArithmeticError("norm or transport")
    return p.observe(pos,tag,norm_error=error,edge=edge,excitation=excitation.tolist())


def run(path,grid):
    args=p.setting(path)
    L,nk,n,method=GRIDS[grid]
    steps=max(n//16,4*round(n*args[1]/400))
    return dict(parameters=dict(path=path,grid=grid),protocol=list(args),
                grid=[L,nk,steps,method],**solve(*args,L,nk,steps,method))


def checks():
    from . import test_spectral
    from .. import test_walk
    suite=unittest.TestSuite(unittest.defaultTestLoader.loadTestsFromModule(m)
                             for m in (test_spectral,test_walk))
    if not unittest.TextTestRunner().run(suite).wasSuccessful():
        raise AssertionError("independent spectral tests")


def score():
    data,hashes=p.collect("drift-spectrum",dict(path=p.PATHS,grid=GRIDS),
                         revision_group=lambda x:x["grid"]=="wide" and
                             x["path"] in ("pass20","turn20","pass30","turn30"))
    rows={}
    for path in p.PATHS:
        values={g:data[path,g] for g in GRIDS}
        target=values["wide"]["fit"]
        rows[path]=dict(target=target,all_grids=values,
                 signed_changes={g:q["fit"]-target for g,q in values.items()},
                 max_fine_change=max(abs(values[g]["fit"]-target)
                           for g in ("time","space","deep","momentum","midpoint")))
    return dict(rows=rows,inputs=hashes)


if __name__=="__main__":
    mode,*args=sys.argv[1:]
    if mode=="trial":
        evidence("cycle",run(*args))
    elif mode=="pilot":
        checks()
        evidence("first",run("fast2","base"))
    elif mode=="score":
        checks()
        evidence("comparison",score())
    else:
        raise ValueError(mode)
    verdict("diagnostic")
