"""Signed drift from a cycle of local couplings on a chain of ytterbium wells."""
import math
import sys
import unittest
import numpy as np
from scipy.constants import h, atomic_mass
from rip_queue.science import evidence, verdict

D=532.e-9
# Mass-number approximation, sensitivity evaluated separately.
RATE=2*np.pi*h/(8*171*atomic_mass*D**2)*.001  # recoil radians per millisecond
READINGS={"forward":(.94,.07),"sliding":(.94,.04)}
PERIODS={"forward":50.,"sliding":50.,"backward":50.,
         "pass20":100.,"turn20":100.,"pass30":100.,"turn30":100.}
SPEEDS=(1.,2.,3.,5.,8.,12.,16.,20.,25.,30.,40.,50.)
PATHS=tuple(PERIODS)+("fast","fixed")


def schedule(tag,s):
    if tag in ("pass20","turn20","pass30","turn30"):
        # Fig. S6. Only the direction of the second phase sweep changes.
        first=np.clip(s*4,0.,1.)
        second=np.clip(s*4-2,0.,1.)
        phase=(first+(1 if tag.startswith("pass") else -1)*second)*np.pi/2
        long=30.-10*np.clip(4*s-1,0.,1.)+10*np.clip(4*s-3,0.,1.)
        return float(tag[-2:]),long,phase
    if tag not in PATHS:
        raise ValueError(tag)
    shape={"backward":-1.,"fixed":0.}.get(tag,1.)
    return (0. if tag=="sliding" else (30. if tag=="fast" else 20.),
            np.full_like(s,40. if tag=="sliding" else 30.),shape*np.pi*s)


def matrices(tag,s,n,k,link):
    """Bloch representation of a nearest-neighbour finite difference chain, in recoil units."""
    short,long,phase=schedule(tag,s)
    z=np.arange(n)/n
    j=(n/np.pi)**2
    v=-short*np.cos(2*np.pi*z)**2-long[:,None]*np.cos(np.pi*z-phase[:,None])**2
    A=-j*(np.eye(n,k=1)+np.eye(n,k=-1)).astype(complex)
    A[-1,0]=-j*link*np.exp(1j*k)
    A[0,-1]=A[-1,0].conjugate()
    matrix=np.broadcast_to(A,(len(s),n,n)).copy()
    i=np.arange(n)
    matrix[:,i,i]=v+2*j
    return matrix


def phases(nk):
    return ((np.arange(nk)+.5)/nk-.5)*2*np.pi


def winding(tag,n,nk,steps,link=1.):
    """Independent slow-cycle limit from the occupied band, without counting path turns."""
    states=[]
    gap=math.inf
    for k in phases(nk):
        values,vectors=np.linalg.eigh(matrices(tag,np.arange(steps)/steps,n,k,link))
        gap=min(gap,float(min(values[:,1]-values[:,0])))
        states.append(vectors[:,:,0])
    states=np.array(states)
    overlap=(states.conj()*np.roll(states,-1,axis=0)).sum(axis=2)
    product=np.prod(overlap/np.abs(overlap),axis=0)
    increments=-np.angle(np.roll(product,-1)/product)/(2*np.pi)
    return dict(drift=float(increments.sum()),gap=gap,minimum_overlap=float(np.min(abs(overlap))),
                largest_step=float(max(abs(increments))))


def propagate(tag,n,nk,steps,period,cycles,link=1.,pace=1.,method="slice"):
    """Inter-cell current with exact constant slices or a centred implicit step."""
    if steps%4 or not 0<=link<=1 or period<=0 or method not in ("slice","cayley"):
        raise ValueError("protocol")
    dt=period*RATE*pace/steps
    j=(n/np.pi)**2*link
    z=np.arange(n)/n
    pos=np.zeros(cycles)
    flux=np.zeros(cycles)
    excited=np.zeros(cycles)
    err=continuity=0.
    klist=phases(nk) if link else [0.]
    for k in klist:
        _,initial=np.linalg.eigh(matrices(tag,np.array([0.]),n,k,link)[0])
        base=initial[:,0]
        state=base.copy()
        inside=float(abs(state)**2@z)
        values,V=np.linalg.eigh(matrices(tag,(np.arange(steps)+.5)/steps,n,k,link))
        if method=="slice":
            step=np.exp(-.5j*dt*(values-values[:,:1]))
            # Integral of exp(i(E_m-E_l)t) around the slice midpoint.
            kernel=np.sinc((dt/(2*np.pi))*(values[:,:,None]-values[:,None,:]))
            left=V[:,-1,:].conj()
            right=V[:,0,:]*np.exp(1j*k)
        else:
            step=1/(1+.5j*dt*(values-values[:,:1]))
            phase=np.exp(1j*k)
        summed=0.
        for cycle in range(cycles):
            old=abs(state)**2
            bonds=np.zeros(n)
            for i in range(steps):
                mid=(V[i].conj().T@state)*step[i]
                if method=="slice":
                    summed+=2*j*dt*((mid.conj()*left[i])@(kernel[i]@(mid*right[i]))).imag
                    state=V[i]@(step[i]*mid)
                else:
                    half=V[i]@mid
                    bonds[:-1]+=2*dt*(n/np.pi)**2*(half[:-1].conj()*half[1:]).imag
                    bonds[-1]+=2*j*dt*(half[-1].conj()*phase*half[0]).imag
                    state=2*half-state
            if method=="cayley":
                summed+=bonds[-1]
                mismatch=abs(state)**2-old-np.roll(bonds,1)+bonds
                continuity=max(continuity,float(max(abs(mismatch))))
            err=max(err,float(abs(np.vdot(state,state)-1)))
            flux[cycle]+=summed
            pos[cycle]+=summed+float(abs(state)**2@z)-inside
            excited[cycle]+=1.-abs(np.vdot(base,state))**2
    if not np.isfinite(pos).all() or max(err,continuity)>2.e-8:
        raise ArithmeticError("lost norm")
    return dict(position=(pos/len(klist)).tolist(),crossing=(flux/len(klist)).tolist(),
                excitation=(excited/len(klist)).tolist(),norm_error=err,
                continuity=continuity if method=="cayley" else None)


def score(tag,prediction):
    if tag not in READINGS:
        return None
    y,se=READINGS[tag]
    return dict(observed=y,width=se,predicted=prediction,signed=prediction-y,
                z=(prediction-y)/se,within_two=bool(abs(prediction-y)<=2*se))


def pilot():
    from . import test_walk
    if not unittest.TextTestRunner().run(unittest.defaultTestLoader.loadTestsFromModule(test_walk)).wasSuccessful():
        raise AssertionError("connected walk")
    rows={}
    for tag,T in PERIODS.items():
        limit=winding(tag,20,16,128)
        trial=propagate(tag,16,6,1024,T,2)
        rows[tag]=dict(limit=limit,finite=trial,ideal_score=score(tag,limit["drift"]),
                       provisional=score(tag,trial["position"][0]))
    return rows


if __name__=="__main__":
    evidence("pump",pilot())
    verdict("diagnostic")
