"""Construct fixed hardware. Nothing in these transitions depends on the requested reading."""
from functools import lru_cache
from types import SimpleNamespace
import json
from math import pi,sqrt
import numpy as np
from . import fit, pointer as p, manufacture as m
from .recovery import recover


@lru_cache(None)
def issued(name):
    row = json.loads((fit.HERE/"fits.json").read_text())["results"][name]
    if row["flags"] or row["old"]:
        raise ValueError("Incomplete fit")
    return row


def split(side,rest,r):
    pos = {0:rest,**{x:a/r for x,a in zip((18,30,42,54,66),side,strict=True)}}
    if r==2:
        pos.update({-x:v for x,v in list(pos.items()) if x})
    return pos


def central(signal,angle=None):
    """Apply one fixed two-mode analyzer to the collected modes."""
    c,o,dark = p.collect(signal)
    if abs(dark)>1e-13:
        raise ValueError("Dark mode occupied")
    if angle is None:
        z = o*np.exp(-1j*112*pi/128)
        return (sqrt(2)*c+z)/sqrt(3),(-c+sqrt(2)*z)/sqrt(3)
    z = 1j*o*np.exp(-1j*angle*pi/128)
    return (c+z)/sqrt(2),(c-z)/sqrt(2)


def input_state(n,signal,angle=None):
    from math import comb
    c,o = central(signal,angle)
    return np.array([sqrt(comb(n,k))*c**(n-k)*o**k for k in range(n+1)])


@lru_cache(None)
def joint_chip(r):
    row = issued(f"joint-{r}")
    n,hi = row["n"],row["hi"]
    d = hi["m"]
    side = [np.array(fit.unpack(v,d),complex) for v in hi["raw"]]
    blocks = split(side,np.eye(d)-sum(side),r)
    mats = [np.linalg.cholesky(a).conj().T for a in blocks.values()]
    # Occupations above the retained subspace go to distinct rails at zero.
    a = np.vstack(mats)
    dim = n+1-d
    iso = np.zeros((len(a)+dim,n+1),complex)
    iso[:len(a),:d] = a
    iso[len(a):,d:] = np.eye(dim)
    positions = np.r_[np.repeat(list(blocks),d),np.zeros(dim,int)]
    route = np.sign(positions)*np.minimum(np.arange(67)[:,None],np.abs(positions))
    phases,layers = m.mesh(iso)
    complete = m.dense(len(positions),phases,layers)
    err = np.linalg.norm(complete[:,:n+1]-iso,2)
    audit = dict(mesh=float(err),colors=len(positions),rotations=sum(len(k) for k,c,s in layers),
                 layers=len(layers))
    return m.Chip(n,layers,phases,route,tuple(blocks),37+1+n+1+len(layers)+66+1,audit)


def joint_out(chip,signal):
    v = input_state(chip.n,signal)
    state = np.zeros((len(v),len(chip.phases)),complex)
    state[:,0] = v
    x = p.mix(p.capture(state,chip.n),chip)
    tags = np.zeros((*x.shape,len(chip.stations)+1),complex)
    tags[:,:,0] = x
    y = p.mark(tags,chip,pi/2)
    return np.sum(abs(y[:,:,1:])**2,axis=(0,1))


def joint_blocks(chip):
    y = m.dense(len(chip.phases),chip.phases,chip.layers)[:,:chip.n+1]
    return [y[chip.route[-1]==a] for a in chip.stations]


@lru_cache(None)
def count_chip(r,angle):
    row = issued(f"count-{r}-{-angle}")
    if angle!=row["angle"]:
        raise ValueError("Different analyzer")
    n = row["n"]
    d = n+1
    counts = np.arange(d)
    f = np.exp(-2j*pi*np.outer(counts,counts)/d)/sqrt(d)
    phases,layers = m.mesh(f)
    gram = np.array(row["hi"]["kernel"],float).T/fit.UNIT
    omit = np.array([fit.UNIT-sum(w) for w in row["hi"]["kernel"]])/fit.UNIT
    law = split(gram,omit,r)
    amplitudes = np.sqrt(np.array(list(law.values())).T)
    # A separate real splitter tree per pointer level, all at the same site.
    angles = np.arctan2(np.linalg.norm(np.triu(np.ones((len(law),len(law))),1)[None,:,:]*
                                       amplitudes[:,None,:],axis=2),amplitudes)[:,:-1]
    # Cosine leaves each output behind and sine advances the remaining amplitude.
    rem = np.ones(d)
    made = np.zeros_like(amplitudes)
    for j,t in enumerate(angles.T):
        made[:,j] = rem*np.cos(t)
        rem = rem*np.sin(t)
    made[:,-1] = rem
    if np.max(abs(made-amplitudes))>1e-11:
        raise ArithmeticError("Splitters")
    route = np.sign(list(law))*np.minimum(np.arange(67)[:,None],np.abs(list(law)))
    return SimpleNamespace(n=n,angle=angle,stations=tuple(law),route=route,phases=phases,layers=layers,
                           amplitudes=made,ideal=amplitudes,
                           arrival=37+1+1+1+len(layers)+len(law)-1+66+1,
                           audit=dict(colors=d*len(law),layers=len(layers),
                                      rotations=sum(len(j) for j,a,b in layers)+angles.size))


@lru_cache(None)
def meter(n,gain):
    d = n+1
    v = np.arange(d)
    return np.exp(2j*pi*gain*np.outer(v,v)/d)


def count_trial(chip,k,gain):
    signal = p.prepare(k)
    x = input_state(chip.n,signal,chip.angle)
    phase = meter(chip.n,gain)
    z = p.mix(x[:,None]*phase/sqrt(len(x)),chip)
    # Condition on physical cursor modes, never on a measured or computed count.
    branch = z[:,:,None]*chip.amplitudes[None,:,:]
    tags = np.sum(abs(branch)**2,axis=(0,1))
    # Export a local position tag on return and reverse the Fourier and phase contacts.
    back = p.mix(branch,chip,True)*phase.conj()[:,:,None]
    zero = back.sum(axis=1)/sqrt(len(x))
    prob = float(np.sum(abs(zero)**2))
    ent = np.tensordot(x.conj(),back,axes=1)
    return dict(position=tags.tolist(),norm=float(sum(tags)),blank=prob,
                source=float(np.sum(abs(ent)**2)),inverse=float(tags@tags),
                copy_error=float(np.linalg.norm(z-np.diag(x))),
                kernel_error=float(np.linalg.norm(tags-abs(x)**2@chip.ideal**2)))


def restoration(chip,joint):
    """Compare two returns from exactly the same retained position record."""
    labels = range(104,121)
    x = np.column_stack([input_state(chip.n,p.prepare(i),None if joint else chip.angle)
                         for i in labels])/sqrt(len(labels))
    if joint:
        blocks = joint_blocks(chip)
    else:
        blocks = [np.diag(a) for a in chip.amplitudes.T]
    result = recover(x,blocks)
    if not joint:
        result["uncompute"] = float(sum(abs(np.trace(x.conj().T@a@x))**2 for a in blocks))
        result["uncompute_average"] = float(
            sum(np.sum(abs(np.diag(x.conj().T@a@x))**2)*len(labels) for a in blocks))
    # A polar map on the collective rails, followed by the inverse shift, returns
    # every source quantum. For a count receiver it additionally needs a shift
    # into the cursor, followed by the polar map and a shift back.
    result["return_steps"] = (1+66+result["polar_depth"]+(1 if joint else 2)*chip.n+
                              (0 if joint else 1+len(chip.layers)+1)+1+37)
    result["return_colors"] = (chip.n+1)*len(chip.stations)
    return result
