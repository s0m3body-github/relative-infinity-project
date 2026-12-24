"""Local norm-preserving rotations on alternating pairs. Each step has finite support."""
import math
import sys
import unittest
import numpy as np
from rip_queue.science import evidence,verdict
from .. import pump
from . import protocol as p

LAWS=("mass","linear","rational")
# n micro-sites, occupied momenta, largest J dt, preparation or contact intervention
GRIDS={"core":(20,12,.45,"intact"),"rapid":(20,12,.18,"intact"),
       "slow":(20,12,.85,"intact"),"coarse":(16,12,.45,"intact"),
       "fine":(24,12,.45,"intact"),"dense":(32,12,.45,"intact"),
       "wide":(20,24,.45,"intact"),"mirror":(20,12,.45,"mirror"),
       "cut":(20,12,.45,"cut"),"erase":(20,12,.45,"erase"),
       "prepared":(20,12,.45,"prepared"),"weak":(20,12,.45,"weak")}


def angle(rule,x):
    if rule=="mass":
        return math.atan(x)
    if rule=="linear":
        return x
    if rule=="rational":
        return 2*math.atan(x/2)
    raise ValueError(rule)


def contacts(n,ks,theta,boundary,mirror,erase=False):
    """For each output site specify stay and receive coefficients, and its sole partner."""
    layers=[]
    for parity,turn in ((int(mirror),theta/2),(1-int(mirror),theta)):
        left=np.arange(parity,n,2)
        right=(left+1)%n
        src=np.empty(n,dtype=int)
        src[left],src[right]=right,left
        a=np.full((n,1),turn)
        if parity:
            a[[0,-1]]*=boundary
        stay=np.cos(a)
        take=1j*np.sin(a)*np.ones((1,len(ks)))
        if parity:
            take[-1]*=np.exp(1j*ks)
            take[0]*=np.exp(-1j*ks)
        if erase:
            stay,take=stay**2,abs(take)**2
        layers.append((stay,take,src,parity))
    return (layers[0],layers[1],layers[0])


def local_phase(tag,t,n,dt):
    short,long,phi=pump.schedule(tag,t)
    x=np.arange(n)*np.pi/n
    v=-short*np.cos(2*x)**2-long[:,None]*np.cos(x-phi[:,None])**2
    return np.exp(-.5j*dt*v)


def prepare(tag,n,ks,theta,dt,boundary,mirror,prepared):
    """Select the stationary mode of the frozen first step by proximity to the ground band."""
    phase=local_phase(tag,np.array([0.]),n,dt)[0]
    z=[]
    fidelity=1.
    for k in ks:
        H=pump.matrices(tag,np.array([0.]),n,k,boundary)[0]
        ground=np.linalg.eigh(H)[1][:,0]
        U=np.diag(phase)
        for stay,take,src,_ in contacts(n,np.array([k]),theta,boundary,mirror):
            U=stay*U+take*U[src]
        U=phase[:,None]*U
        modes=np.linalg.eig(U)[1]
        weights=abs(ground.conj()@modes)**2
        best=int(np.argmax(weights))
        fidelity=min(fidelity,float(weights[best]))
        z.append(ground if prepared else modes[:,best])
    return np.column_stack(z),fidelity


def erased(z,layers,steps,cycles):
    """Phase erasure after every pair interaction. Lift the crossing counter into the map."""
    n=len(z)
    W=np.eye(n+1)
    for stay,take,src,odd in layers:
        before=W[0].copy()
        W[:n]=stay*W[:n]+take[:,:1]*W[src]
        if odd:
            W[n]+=W[0]-before
    one=np.linalg.matrix_power(W,steps)
    x=np.r_[np.mean(abs(z)**2,axis=1),0.]
    location=np.arange(n)/n
    initial=location@x[:-1]
    pos=[]
    crossing=[]
    err=0.
    for _ in range(cycles):
        x=one@x
        err=max(err,abs(float(x[:-1].sum())-1))
        crossing.append(float(x[n]))
        pos.append(x[n]+location@x[:-1]-initial)
    return np.array(pos),crossing,err


def solve(tag,ms,cycles,n,nk,target,rule,variant):
    if n%2 or n<4 or not 0<target<=1 or ms<=0 or variant not in (
            "intact","cut","weak","erase","prepared","mirror"):
        raise ValueError("protocol")
    J=(n/np.pi)**2
    steps=4*math.ceil(ms*pump.RATE*J/(4*target))
    dt=ms*pump.RATE/steps
    theta=angle(rule,dt*J)
    boundary={"cut":0.,"weak":.5}.get(variant,1.)
    ks=pump.phases(nk) if boundary else np.array([0.])
    mirror=variant=="mirror"
    z,fidelity=prepare(tag,n,ks,theta,dt,boundary,mirror,variant=="prepared")
    layers=contacts(n,ks,theta,boundary,mirror,variant=="erase")
    if variant=="erase":
        positions,crossing,err=erased(z,layers,steps,cycles)
    else:
        location=np.arange(n)/n
        initial=location@np.mean(abs(z)**2,axis=1)
        flux=np.zeros(len(ks))
        err=0.
        positions=np.zeros(cycles)
        crossing=[]
        for c in range(cycles):
            for start in range(0,steps,4096):
                t=(np.arange(start,min(steps,start+4096))+.5)/steps
                for phi in local_phase(tag,t,n,dt):
                    z*=phi[:,None]
                    for stay,take,src,odd in layers:
                        prior=z
                        z=stay*z+take*z[src]
                        if odd and boundary:
                            flux+=abs(z[0])**2-abs(prior[0])**2
                    z*=phi[:,None]
            density=abs(z)**2
            err=max(err,float(max(abs(density.sum(axis=0)-1))))
            crossing.append(float(flux.mean()))
            positions[c]=crossing[-1]+location@density.mean(axis=1)-initial
    if not np.isfinite(positions).all() or err>2e-8:
        raise ArithmeticError("lost occupancy")
    return p.observe(positions,tag,crossing=crossing,norm_error=err,steps=steps,angle=theta,
                     minimum_overlap=fidelity,free_curvature=math.tan(theta)/(dt*J))


def run(path,rule,grid):
    args=p.setting(path)
    return dict(parameters=dict(path=path,rule=rule,grid=grid),protocol=list(args),
                grid=list(GRIDS[grid]),**solve(*args,*GRIDS[grid][:3],rule,GRIDS[grid][3]))


def checks():
    from . import test_exchange
    suite=unittest.defaultTestLoader.loadTestsFromModule(test_exchange)
    if not unittest.TextTestRunner().run(suite).wasSuccessful():
        raise AssertionError("local contacts")


def common_window(forward,backward):
    a,b=forward["position"],backward["position"]
    if len(a)!=6 or len(b)!=5:
        raise ValueError("unmatched forward and backward windows")
    return p.trials.fitted(a[:5]),p.trials.fitted(b)


def score():
    data,hashes=p.collect("drift-contacts",dict(path=p.PATHS,rule=LAWS,grid=GRIDS))
    results={}
    for rule in LAWS:
        results[rule]={}
        for g in GRIDS:
            group={path:data[path,rule,g] for path in p.PATHS}
            f={k:v["fit"] for k,v in group.items()}
            forward,backward=common_window(group["forward"],group["backward"])
            out=dict(rows=group,reverse_defect=forward+backward,
                     first_five=[forward,backward],above_zero=forward-f["fixed"],
                     contrast20=f["pass20"]-f["turn20"],contrast30=f["pass30"]-f["turn30"],
                     both=all(group[k]["measurement"]["within_two"] for k in pump.READINGS))
            if g=="erase" and abs(forward-backward)>1e-8:
                raise ArithmeticError("drive leaked through dephasing")
            if g=="cut" and any(any(r["crossing"]) for r in group.values()):
                raise ArithmeticError("severed link")
            results[rule][g]=out
    return dict(results=results,inputs=hashes)


if __name__=="__main__":
    mode,*args=sys.argv[1:]
    if mode=="trial":
        evidence("cycle",run(*args))
    elif mode=="pilot":
        checks()
        evidence("first",run("fast5","mass","core"))
    elif mode=="score":
        checks()
        evidence("comparison",score())
    else:
        raise ValueError(mode)
    verdict("diagnostic")
