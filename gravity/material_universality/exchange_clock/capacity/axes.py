"""Directional and interaction tests for proposed finite Lorentz transformations."""
from itertools import product
import sys
import unittest
import numpy as np
from rip_queue.science import evidence,verdict

I=np.eye(2)
X=np.array([[0,1],[1,0]])
Y=np.array([[0,-1j],[1j,0]])
Z=np.diag([1,-1])
G=[np.kron(X,v) for v in (X,Y,Z)]+[np.kron(Z,I)]
ONE=np.eye(4,dtype=complex)
WORDS=("ordered","palindrome","cycle")
REPEATS=(1,2,4,8,16,32,64,128)


def gates(name):
    if name=="ordered":return [(i,1.) for i in range(4)]
    if name=="palindrome":return [(i,.5) for i in (3,0,1,2,2,1,0,3)]
    if name=="cycle":
        return [(i,1/6) for x,y,z in [(0,1,2),(1,2,0),(2,0,1)] for i in (3,x,y,z,z,y,x,3)]
    raise ValueError(name)


def spectrum(name,n,m,p):
    # A cycle composed of n identical subcycles. In this range the eigenphases
    # unwrap uniquely from one subcycle. The low momentum speed defines c.
    u=np.broadcast_to(ONE,(len(p),4,4))
    for j,fraction in gates(name):
        t=(p[:,j] if j<3 else np.full(len(p),m))*fraction/n
        u=(np.cos(t)[:,None,None]*ONE-1j*np.sin(t)[:,None,None]*G[j])@u
    if np.max(abs(u.conj().transpose(0,2,1)@u-ONE))>2.e-13:raise ValueError("unitarity")
    levels=np.sort(-np.angle(np.linalg.eigvals(u))*n,axis=1)
    if np.any(levels[:,1]>=0) or np.any(levels[:,2]<=0):raise ValueError("band")
    return levels[:,2:]


def corner(name,m):
    # Rightmost path in x, y and z simultaneously. Maximize over internal states.
    u=ONE
    for j,f in gates(name):
        a=(ONE+G[j])/2 if j<3 else np.cos(m*f)*ONE-1j*np.sin(m*f)*G[j]
        u=a@u
    return float(np.linalg.norm(u,ord=2)**2)


def collision(a,y):
    # Two opposite photons feeding two equal rest modes. No scattering rate assumed.
    s=np.sin(a)
    k1,k2=np.arcsin(s*np.exp([y,-y]))
    b=np.arcsin(np.tan(a)*np.sinh(y))
    w=np.arcsin(s*np.cosh(y))
    ordinary=np.arccos(np.cos(a)*np.cos(a*np.sinh(y)))-a*np.cosh(y)
    np.testing.assert_allclose(np.cos(w),np.cos(a)*np.cos(b),atol=1.e-14,rtol=0.)
    return dict(a=a,rapidity=y,ordinary=float(ordinary),energy=float(k1+k2-2*w),
                momentum=float(k1-k2-2*b),pseudo_energy=float(np.sin(k1)+np.sin(k2)-2*np.sin(w)),
                pseudo_momentum=float(np.sin(k1)-np.sin(k2)-2*np.cos(a)*np.sin(b)))


def trial(name,n):
    j=np.arange(1024)
    az=np.pi*(3-np.sqrt(5))*j
    z=1-(2*j+1)/len(j)
    r=np.sqrt(1-z*z)
    d=np.vstack([np.eye(3),np.ones(3)/np.sqrt(3),[.6,.8,0.],
                 np.stack([r*np.cos(az),r*np.sin(az),z],axis=1)])
    scans=[]
    for mass,p in product((0.,.04,.2),(.05,.2,.4,.8)):
        bands=spectrum(name,n,mass,p*d)
        ref=np.hypot(mass,p)
        errors=bands/ref-1
        worst=np.unravel_index(abs(errors).argmax(),errors.shape)
        scans.append(dict(mass=mass,p=p,axis=errors[0].tolist(),diagonal=errors[3].tolist(),
                direction=d[worst[0]].tolist(),worst=float(errors[worst]),
                spread=float(np.ptp(errors)),splitting=float(max(abs(errors[:,0]-errors[:,1])))))
    return dict(name=name,n=n,scans=scans,corner=corner(name,0.),corner_massive=corner(name,.2))


def reduce(packets):
    todo=set(product(WORDS,REPEATS))
    rows={}
    for p,f in packets:
        a=f["axes.json"]
        key=(p["order"],p["repeats"])
        if key not in todo or key!=(a["name"],a["n"]):raise ValueError("unexpected word")
        todo.remove(key)
        rows[f"{key[0]}/{key[1]}"]=a
    if todo:raise ValueError("missing directions")
    summary={}
    for name in WORDS:
        def fixed(n):
            return next(t for t in rows[f"{name}/{n}"]["scans"] if t["mass"]==0 and t["p"]==.4)
        summary[name]=dict(corner=rows[f"{name}/1"]["corner"],
                           worst=[fixed(n)["worst"] for n in REPEATS],
                           spread=[fixed(n)["spread"] for n in REPEATS])
    return dict(rows=rows,summary=summary,repeats=REPEATS,
                events=[collision(a,y) for a,y in product((.002,.01,.05,.1,.2),(-1.5,-.4,0.,.4,1.,1.5))])


if __name__=="__main__":
    if sys.argv[1]=="reduce":
        from rip_queue.parallel_reductions import parents
        packets,hashes=parents("capacity-axes")
        evidence("readings",dict(reduce(packets),inputs=hashes))
    else:
        from . import test_axes
        suite=unittest.defaultTestLoader.loadTestsFromModule(test_axes)
        if not unittest.TextTestRunner().run(suite).wasSuccessful():raise ValueError("direction checks")
        evidence("axes",trial(sys.argv[1],int(sys.argv[2])))
    verdict("diagnostic")
