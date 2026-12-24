"""Preserve detector branches and total Pauli error. Vary only direction and calibration."""
from pathlib import Path
from itertools import product
import csv
import numpy as np
from rip_queue.data import sha
from .. import frames as f, receiver, records
from . import readout

DATA = Path(__file__).with_name("device")
TIMES = ("budget","early","average","late","absolute")
BAR = ("rounded","measured","accepted","low","high")
LINKS = ("optical","aligned","herald00","herald01","herald10","herald11")
PAULI = (f.I,*f.S)
BASIS = np.array([np.kron(a,b) for a,b in product(PAULI,repeat=2)])
FOUR = ("00","01","10","11")
PANEL = ("X","Y","Z","avg")


def manifest():
    return {path.name:sha(path) for path in sorted(DATA.glob("*.csv"))}


def links(key):
    return dict(readout.links())[key]


def read(site,table,count):
    with (DATA/f"rep_readout_{site}_{table}.csv").open(newline="") as src:
        row, = [r for r in csv.DictReader(src) if int(r["nof_readouts"])==count]
    return row


def detector(stage,mode,unconditional):
    """Rows are true projectors, columns are reported labels. Row deficits are rejects."""
    memory,comm = f.READOUT[stage]
    valid = np.ones(2)
    if mode!="rounded" or unconditional:
        site = ("bob","charlie")[stage]
        count = 1 if unconditional else 2
        ro = read(site,"fidelities",count)
        reject = read(site,"rejected_data",count)
        delta = {"low":-2.,"high":2.}.get(mode,0.)
        memory = [np.clip(float(ro["F"+i])+delta*float(ro["uF"+i]),0.,1.) for i in "01"]
        if mode in ("accepted","low","high"):
            valid = [1-float(reject["init"+i]) for i in "01"]
    return np.array([[valid[i//2]*f.prob(i,j,(memory,comm)) for j in range(4)]
                     for i in range(4)])


def channels(key,survival=None):
    # Table V and the Communication qubit coherence notebook, times in seconds.
    n = np.arange(1,1000)
    if key=="early":
        n = np.array([1])
    if key=="late":
        n = np.array([1000])
    ones = np.ones(len(n))
    if key=="budget":
        axes = [np.array([ones,*([gain*ones]*3)]).T for gain in (.96,1.,1.)]
        projection = 0.
    else:
        axes = []
        projection = 0.
        for start,end,xy,z in ((.0088,.0187,(.4889,.54,1.07),(.493,.459,1.04)),
                              (.0011,.006,(.4634,.177,1.47),(.4738,.130,1.41)),
                              (.0048,.0098,(.4936,.56,.92),(.4897,.357,1.67))):
            t = start+(end-start)*(n-1)/999
            def factor(row):
                a,scale,shape = row
                return (2*a if key=="absolute" else 1.)*np.exp(-(t/scale)**shape)
            v,w = factor(xy),factor(z)
            # Complete positivity of the unital Pauli map requires 2v <= 1+w.
            admissible = np.minimum(v,(1+w)/2)
            projection = max(projection,float(np.max(v-admissible)))
            axes.append(np.column_stack([ones,admissible,admissible,w]))
    s = np.exp(-(n/5300)**1.1)
    if survival is not None:
        s = np.asarray(survival)
        if s.shape!=n.shape or not np.all((s>=0)&(s<=1)):
            raise ValueError("invalid matched storage sequence")
    memory = np.column_stack([ones,s,s,ones])
    def pair(a,b):
        return (a[:,:,None]*b[:,None,:]).reshape(len(n),16)
    # Average the unnormalized joint state over a shared attempt number BEFORE selection.
    return pair(axes[0],memory).T @ pair(axes[1],axes[2])/len(n),projection


def hit(rho,p,loss):
    return (1-.75*loss)*rho+.75*loss*f.apply(np.kron(f.I,p),rho)


def branches(rho,stage,matrix):
    last = 2 if stage==0 else 1
    state = f.apply(f.kron(f.I,f.G,np.eye(last)),rho).reshape(2,4,last,2,4,last)
    parts = np.array([state[:,i,:,:,i,:].reshape(2*last,2*last) for i in range(4)])
    raw = np.einsum("ij,iab->jab",matrix,parts)
    return np.array([f.apply(f.kron(f.I,f.CORRECTIONS[j]) if stage==0 else
                             f.RY@f.CORRECTIONS[3-j],b) for j,b in enumerate(raw)])


def corners(source,timing,bar,survival=None):
    return source_corners(links(source),timing,bar,survival)


def source_corners(pair,timing,bar,survival=None):
    ab,bc = pair
    ab = f.apply(f.kron(f.I,f.H),ab)
    weights,projected = channels(timing,survival)
    m1,m2 = (detector(i,bar,False) for i in range(2))
    any2 = detector(1,bar,True)
    result = np.empty((3,3,6,5,2))
    def expansion(pair):
        c = np.einsum("kij,ji->k",BASIS,pair)/4
        return (BASIS*c[:,None,None]).reshape(16,16)
    for i,axis in enumerate(f.S):
        left = expansion(hit(ab,axis,.12))
        joint = (left.T@weights@expansion(bc)).reshape(4,4,4,4).transpose(0,2,1,3).reshape(16,16)
        np.testing.assert_allclose(joint.trace(),1.,atol=1.e-12)
        ac = branches(joint,0,m1)[[0,2]].sum(axis=0)
        for j,axis2 in enumerate(f.S):
            stored = hit(ac,axis2,.14)
            for k,(spin,sign) in enumerate(product(f.S,(1,-1))):
                target = (f.I+sign*spin)/2
                full = f.kron(stored,target).reshape((2,)*6).transpose(0,2,1,3,5,4).reshape(8,8)
                out = np.concatenate([branches(full,1,m2),branches(full,1,any2).sum(axis=0,keepdims=True)])
                result[i,j,k,:,0] = .993*np.trace(out@target,axis1=-2,axis2=-1).real
                result[i,j,k,:,1] = np.trace(out,axis1=-2,axis2=-1).real
    if np.min(result[...,1])<=0 or np.any(result[...,0]>result[...,1]+1.e-12):
        raise ArithmeticError("invalid branch probabilities")
    return result,dict(projection=projected)


def pool(cell):
    x = cell[...,0,:]+cell[...,2,:]
    return x[...,0]/x[...,1],x[...,1]


def observables(cell):
    six,accepted = pool(cell)
    def average(data):
        axes = data.reshape(*data.shape[:-1],3,2).mean(axis=-1)
        return np.concatenate([axes,data.mean(axis=-1,keepdims=True)],axis=-1)
    all_scores = cell[...,0]/cell[...,1]
    return dict(six=six,pooled=average(six),outcomes=all_scores[...,:4].mean(axis=-2),
                unconditional=average(all_scores[...,4]))


def readings():
    g = receiver.gates()
    return dict(six={k:receiver.states()[k][1:] for k in f.LABELS},
                pooled=g["15 ns"],outcomes={k:receiver.messages()[k] for k in FOUR},
                unconditional=g["15 ns (unconditional)"])


def report(cell):
    return {name:{k:records.residual(x,o) for (k,o),x in zip(obs.items(),pred,strict=True)}
            for (name,obs),pred in zip(readings().items(),observables(cell).values(),strict=True)}


def mix(n):
    return np.array([(i,j,n-i-j) for i in range(n+1) for j in range(n+1-i)])/n


def scan(cell,n):
    # Same normalized direction weights at both sites. Independent errors given the weights.
    weights = mix(n)
    pairs = (weights[:,:,None]*weights[:,None,:]).reshape(len(weights),9)
    trial = (pairs@cell.reshape(9,-1)).reshape(len(weights),6,5,2)
    stats = observables(trial)
    ok = {}
    ranges = {}
    for key,obs in readings().items():
        y,u = np.array(list(obs.values())).T
        ok[key] = (abs(stats[key]-y)<=2*u).all(axis=1)
    for names in (("six",),("pooled",),("six","pooled"),("six","pooled","outcomes"),
                  ("six","pooled","outcomes","unconditional")):
        mask = np.logical_and.reduce([ok[k] for k in names])
        subset = weights[mask]
        interval = [subset.min(axis=0).tolist(),subset.max(axis=0).tolist()] if len(subset) else None
        ranges["/".join(names)] = dict(count=int(mask.sum()),directions=interval,
                                       witness=subset[0].tolist() if len(subset) else None)
    return dict(points=len(weights),ranges=ranges)


def run(source,timing,bar):
    cell,meta = corners(source,timing,bar)
    # The ratio of two positive mixtures lies inside the single-corner range per sign.
    x = pool(cell)[0][...,:2].reshape(9,2)
    outer = [x.min(axis=0).mean(),x.max(axis=0).mean()]
    fixed = {"isotropic":report(cell.mean(axis=(0,1)))}
    for i,axis in enumerate("XYZ"):
        fixed[axis] = report(cell[i,i])
        fixed["bob-"+axis] = report(cell[i].mean(axis=0))
        fixed["charlie-"+axis] = report(cell[:,i].mean(axis=0))
    return dict(meta=meta,fixed=fixed,outer=outer,
                grids={str(n):scan(cell,n) for n in (30,60,120)})
