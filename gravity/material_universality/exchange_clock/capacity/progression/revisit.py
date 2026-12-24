"""Propagate unresolved energy modes across repeated visits to hydrogen."""
from functools import lru_cache
from itertools import product
import json
from pathlib import Path
import sys
import unittest

import numpy as np
from scipy.special import spherical_jn
from quantum.electron_current.collision_light import angular
from rip_queue.data import sha
from rip_queue.science import evidence, verdict

HERE = Path(__file__).with_name("collision")
HASH = {Path(p).name:h for h,p in (s.split() for s in (HERE/"sources.sha256").read_text().splitlines())}
ATOMS = ("A4","H4","A7","H7")
PATHS = (12,13)
SECTORS = tuple(range(1,17))
MODES = ("first","s","all")
GRID = tuple(product(ATOMS,SECTORS,PATHS,MODES))
ORDER = (1,2,4,8,16,32,64,128,256,512,1024,2048,0)
RATE = .01616037089275616
SPIN = np.array([.25,.75])
LIGHT = 137.035999206
ANGLES = (4,6,8,10,15,20,25,30,40,60,70,80,90,100,120,140)


def source(name):
    f = HERE/name
    if sha(f)!=HASH[name]:
        raise ValueError(f"archive mismatch {name}")
    if name.endswith(".json"):
        return json.loads(f.read_text())
    with np.load(f,allow_pickle=False) as z:
        return dict(z)


def wave(atom,j):
    name = atom+("-54.4000" if atom.endswith("7") else "")+f"-{j}.npz"
    w = source(name)
    if w["j"]!=j or w["energy"]!=54.4 or max(w["defects"].flat)>1.e-7:
        raise ValueError("unreliable incident state")
    return w


def port(j):
    # Shape 162 in the archived library. Outer packets at radii 3.5 and 4.5.
    levels = [(0,j),(1,j-1),(1,j+1)]
    x = np.array([[angular.coulomb(*a,*b,j,1) for b in levels] for a in levels])
    dipole = ((x+x.T)/2)[0]
    a = [1.,0.,0.]-dipole/np.linalg.norm(dipole)
    z = np.kron(np.kron([0.,1.],[0.,0.,1.,1.,0.,0.]),a)
    return z/np.linalg.norm(z)


def cells(orb):
    width = np.zeros(len(orb))
    for ell in set(orb[:,0]):
        ids = np.where((orb[:,0]==ell)&(orb[:,2]>0))[0]
        ids = ids[np.argsort(orb[ids,2])]
        lo = 0.
        for k,i in enumerate(ids):
            hi = (orb[i,2]+orb[ids[k+1],2])/2 if k+1<len(ids) else 2*orb[i,2]-lo
            if hi<=lo:
                raise ValueError("cell ordering")
            width[i] = hi-lo
            lo = hi
    return width


def moments(z,w,r):
    # Exact uniform phase integrals of (1+rD²)/(1-rD²) and D/(1-rD²).
    # All endpoint logarithms have strictly positive real-part arguments.
    if np.any((r<=0)|(r>=1)) or np.any(w<=0):
        raise ValueError("open coupling required")
    a,b = z*np.exp(-.5j*w),z*np.exp(.5j*w)
    root = np.sqrt(r)
    beta = 1+1j*(np.log(1-r*b*b)-np.log(1-r*a*a))/w
    eta = (np.arctanh(root*b)-np.arctanh(root*a))/(1j*root*w)
    return beta,eta


def setup(atom,j,path,scope):
    w = wave(atom,j)
    a,l = w["labels"].T
    levels = w["orbitals"]
    eps = levels[a,2]
    en = 54.4/27.211386245981 + levels[0,2]-eps
    p = np.sqrt(2*en+(en/LIGHT)**2)
    length = (3.5 if path==12 else 4.5)*np.pi
    size = cells(levels)[a]*length*(1+en/LIGHT**2)/p
    z = np.exp(1j*length*p)
    raw = w["outgoing"] @ port(j)
    norm = np.sum(abs(raw)**2,axis=1,keepdims=True)
    u = (-1.)**((levels[a,0]+l-j)/2)*abs(raw)/np.sqrt(norm)
    r = 1/(1+RATE*norm/8)
    selected = eps>0
    if scope!="all":
        selected &= levels[a,0]==0
    if scope=="first" and selected.any():
        selected &= eps==min(eps[selected])
    visible = [(h,int(L),idx) for idx,(v,L) in enumerate(w["labels"])
               for h in (1,2) if v==w["visible"][h]]
    if any(selected[k] for _,_,k in visible):
        raise ValueError("observed channel was split")
    return w["start"],u,r,z,size,selected,visible


def solve(data,n):
    b,u,r,z,size,split,visible = data
    # The stationary return is a rank-one reflection between two passages.
    # Split the incoming vector and the coupling axis isometrically.
    if n:
        ix = np.repeat(np.arange(len(z)),np.where(split,n,1))
        counts = np.where(split[ix],n,1)
        offsets = np.zeros(len(ix))
        offsets[split[ix]] = np.tile((np.arange(n)+.5)/n-.5,int(split.sum()))
        h = size[ix]
        D = z[ix]*np.exp(1j*h*offsets)*np.sinc(h/(2*np.pi*counts))
        b,u = b[:,ix]/np.sqrt(counts),u[:,ix]/np.sqrt(counts)
        den = 1-r*D**2
        B,E = 2/den-1,D/den
        indices = np.searchsorted(ix,[k for _,_,k in visible])
    else:
        D = z*np.sinc(size/(2*np.pi))
        den = 1-r*D**2
        B,E = 2/den-1,D/den
        B[:,split],E[:,split] = moments(z[split],size[split],r)
        indices = [k for _,_,k in visible]
    beta = (u**2*B).sum(axis=1,keepdims=True)
    eta = (u*b*E).sum(axis=1,keepdims=True)
    if min(beta.real.flat)<=0:
        raise ValueError("passivity")
    incoming = (b-2*r*u*D*(eta/beta))/den
    first = D*incoming
    second = first-2*u*(eta/beta)
    y = r*b-(1-r**2)*D*second
    err = 0.
    if n:
        # Power in orthogonal escape channels on each of the two legs.
        lost = (1-r**2)*(1-abs(D)**2)*(abs(incoming)**2+abs(second)**2)
        err = float(abs((abs(y)**2+lost).sum(axis=1)-1).max())
        if err>1.e-7:
            raise ArithmeticError("flux defect")
    return (y-b)[:,indices].T,err


def packet(i,orders=ORDER):
    atom,j,path,scope = GRID[i]
    data = setup(*GRID[i])
    labels = [(h,l) for h,l,_ in data[-1]]
    res,err = zip(*(solve(data,n) for n in orders))
    old = source("full-"+atom+".npz")
    row, = np.where(old["ids"]==path)[0]
    keys = list(map(tuple,old["labels"]))
    expected = old["delta"][row,[keys.index((j,h,l)) for h,l in labels]]
    gap = float(np.max(abs(res[0]-expected)))
    if gap>1.e-9:
        raise ArithmeticError(("old column",atom,j,path,gap))
    values = np.stack((np.real(res),np.imag(res)),axis=-1)
    if not np.isfinite(values).all():
        raise ValueError("nonfinite column")
    return dict(block=i,settings=GRID[i],labels=labels,control=gap,flux=max(err),
                values=values.tolist(),orders=orders,
                last_change=float(abs(res[-1]-res[-2]).max()))


def project(ki,k,j,ell,l,cos):
    radial = np.sqrt(np.pi*(2*j+1))/(1j*np.sqrt(ki*k))*1j**(j-ell)
    return radial * np.array([[angular.cg(l,m,ell,-m,j)*angular.harmonic(ell,-m,c)
                                for c in cos] for m in range(l+1)])


def counts(power,coh,reference,total):
    s,p0,p1 = power[:,:len(ANGLES)]
    p = p0+2*p1
    z = 2*p0-p
    light = 25.72*p+2.808*z
    const = 3*(25.72-.936)
    coh = coh[:len(ANGLES)]
    values = dict(excitation=s+p,two_s=s,two_p=p,s_over_p=s/p,lam=p0/p,
                  real=coh.real/p,P1=(9*z+3*p)/light,P2=-2*const/6.295*coh.real/light,
                  P3=14*const/18.59*coh.imag/light,p_over_Q=p/total)
    return np.array([total if r["channel"]=="integral" else
                     values[r["channel"]][ANGLES.index(r["angle"])] for r in reference])


@lru_cache(maxsize=4)
def detector(atom):
    doc = source("full-"+atom+".json")
    t = source("full-"+atom+".npz")
    if len(t["ids"])!=52 or np.any(t["inc"]):
        raise ValueError("wrong frozen mixture")
    c,w = np.polynomial.legendre.leggauss(192)
    cos = np.r_[np.cos(np.deg2rad(ANGLES)),c]
    ki = float(t["ki"])
    v = t["speeds"]
    raw = np.zeros((3,len(cos),2),complex)
    for h in (1,2):
        k = ki*v[h]
        q = np.sqrt(ki**2+k**2-2*ki*k*cos)
        z = -2*(spherical_jn(h-1,q[:,None]*t["edge"])@t["overlaps"][h])/q**2
        if h==1:
            raw[0] = z[:,None]
        else:
            raw[1] = (1j*z*np.sqrt(3)*(ki-k*cos)/q)[:,None]
            raw[2] = (1j*z*np.sqrt(1.5)*k*np.sqrt(1-cos*cos)/q)[:,None]
    amp = np.broadcast_to(raw,(52,*raw.shape)).copy()
    mat = {}
    for idx,(j,h,l) in enumerate(t["labels"].tolist()):
        col = project(ki,ki*v[h],j,l,h-1,cos)
        amp[:,h-1:h-1+len(col)] += col[None,:,:,None]*(
            t["cols"][idx,:2]-t["cols"][idx,2]+t["delta"][:,idx])[:,None,None,:]
        if j in SECTORS:
            mat[j,h,l] = col
    spin = SPIN[None,None,None,:]
    speed = v[[1,2,2],None]
    mass = t["mass"]/t["mass"].sum()
    def observe(x,prob):
        power = (prob @ ((abs(x)**2) @ spin[0,0,0]).reshape(len(prob),-1)).reshape(3,-1)*speed
        coh = prob @ ((x[:,2]*x[:,1].conj())@SPIN)*v[2]
        return power,coh
    power,coh = observe(amp,mass)
    ref = doc["reference"]
    test = doc["tests"]["fixed/0.0/merged/2053"]
    old = np.array([a/b for a,b in test["counts"]])
    total = old[-1]
    result = counts(power,coh,ref,total)
    diff = abs(result-old)
    error = float(diff.max())
    if error>1.e-9:
        raise ArithmeticError(("angular archive",atom,error,int(diff.argmax()),result[diff.argmax()]))
    subset = [list(t["ids"]).index(k) for k in PATHS]
    base = amp[subset]
    mix = mass[subset]
    orig,phase = observe(base,mix)
    def predict(delta):
        current,coherent = observe(base+delta,mix)
        change = current-orig
        # Integrate only the 2p difference. Keep the archived absolute total.
        q = total+2*np.pi*w @ (change[1,-len(w):]+2*change[2,-len(w):])
        return counts(power+change,coh+(coherent-phase),ref,q)
    return dict(error=error,reference=ref,baseline=old,mat=mat,shape=base.shape,predict=predict)


def score(y,base,ref):
    good = np.array([a["priority"] for a in ref],bool)
    low = np.array([r["lower"] for r in ref])
    high = np.array([r["upper"] for r in ref])
    inside = (y>=low)&(y<=high)
    saved = bool(inside[-1])
    low[-1] = 1.91699984
    protected = good&(base>=low)&(base<=high)
    inside[-1] = low[-1]<=y[-1]<=high[-1]
    return dict(kept=int((good & inside).sum()),lost=np.flatnonzero(protected & ~inside).tolist(),
                missed=np.flatnonzero(good&~inside).tolist(),original_total=saved,
                p40=float(y[61]),q=float(y[-1]))


def reduce(packets):
    todo = set(range(len(GRID)))
    records = {}
    for params,files in packets:
        i = int(params["block"])
        a = files["revisit.json"]
        if (i not in todo or list(GRID[i])!=list(a["settings"]) or a["block"]!=i
                or tuple(a["orders"])!=ORDER):
            raise ValueError("bad sector")
        records[GRID[i]] = a
        todo.remove(i)
    if todo:
        raise ValueError("incomplete")
    out = {}
    for atom in ATOMS:
        det = detector(atom)
        ref,old = det["reference"],det["baseline"]
        result = {}
        for mode in MODES:
            shifts = np.zeros((len(ORDER),2,3,*det["shape"][1:]),complex)
            for path,which in enumerate(PATHS):
                for j in SECTORS:
                    a = records[atom,j,which,mode]
                    data = np.array(a["values"])
                    v = data[...,0]+1j*data[...,1]
                    region = 0 if j==5 else 1 if j in (4,6) else 2
                    for k,(h,l) in enumerate(a["labels"]):
                        c = det["mat"][j,h,l]
                        shifts[:,path,region,h-1:h-1+len(c)] += c[None,:,:,None]*(
                            v[:,k]-v[0,k])[:,None,None,:]
            for group,last in (("5",1),("4-6",2),("1-16",3)):
                for use in ("short","long","both"):
                    key = "/".join((mode,group,use))
                    dif = shifts[:,:,:last].sum(axis=2)
                    if use!="both":
                        dif[:,int(use=="short")]=0.
                    curves = np.stack([det["predict"](x) for x in dif])
                    result[key] = dict(rows=[score(y,old,ref) for y in curves],
                          limit=curves[-1].tolist(),
                          signed=(curves[-1]-[r["observed"] for r in ref]).tolist(),
                          maximum_step=abs(curves-curves[-1]).max(axis=1).tolist())
        out[atom] = dict(reference=ref,baseline=old.tolist(),error=det["error"],comparisons=result)
    return dict(orders=ORDER,atoms=out,control=max(x["control"] for x in records.values()),
                flux=max(x["flux"] for x in records.values()),maximum_last_change=max(
                    x["last_change"] for x in records.values()))


if __name__=="__main__":
    block = sys.argv[1]
    if block=="test":
        from . import test_revisit
        tests = unittest.defaultTestLoader.loadTestsFromModule(test_revisit)
        if not unittest.TextTestRunner().run(tests).wasSuccessful():
            raise AssertionError("continuum and detector checks")
        evidence("preview",packet(GRID.index(("A7",5,12,"all"))))
    elif block=="score":
        from rip_queue.parallel_reductions import parents
        packets,hashes = parents("progress-revisit")
        evidence("revisit",dict(reduce(packets),inputs=hashes))
    else:
        evidence("revisit",packet(int(block)))
    verdict("diagnostic")
