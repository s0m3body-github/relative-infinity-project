"""Lossless excited-state packet on both sides of a reciprocal collision."""
from itertools import product
import numpy as np
from . import echo_store as es

# The entrance atom is transparent to this interaction. Each label is
# (exit grouping, path, sign, far reflection, spin), in this order.
GROUPS = ('sector','angular','energy')
MODES = ('isolated','launch','angular launch')
LAWS = np.array(list(product(range(len(GROUPS)),range(2),range(2),range(len(MODES)),range(3))))
SPIN = np.array(es.SPINS)


def direct(b,raw,angle,phase,groups,mode,strength):
    """Independent dense solve on active groups, leaving inactive exits unchanged."""
    if strength < 0 or mode not in range(3):
        raise ValueError('Nonphysical loading or mode')
    result = np.array(b,complex)
    power = abs(raw)**2
    if strength == 0 or sum(power) <= 1.e-20:
        return result
    load = strength*np.bincount(groups,weights=power)[groups]/8
    take = load>0
    u = raw[take]/np.linalg.norm(raw)
    if mode==2:
        u *= angle[take]
    far = np.eye(len(u),dtype=complex)
    if mode:
        far -= 2*np.outer(u,u.conj())
    d = np.exp(1j*phase[take])
    z = d[:,None]*far*d[None,:]
    g = load[take]
    t = np.sqrt(g*(2+g))/(1+g)
    # Keep the collective reflected amplitude as a separate unknown.
    # This avoids forming a nearly singular dense rank-one block at resonance.
    mat = np.eye(len(g)+1,dtype=complex)
    mat[np.arange(len(g)),np.arange(len(g))] = g - np.expm1(2j*phase[take])
    if mode:
        mat[:-1,-1] = 2*d*u
        mat[-1,:-1] = -d*u.conj()
    inside = np.linalg.solve(mat,np.r_[np.sqrt(g*(2+g))*b[take],0.])[:-1]
    result[take] = b[take]/(1+g) - t*(z@inside)
    return result


def fast(b,raw,angle,phase,groups,mode,strength):
    """Resolve the diagonal flights and one rank-one scattering axis."""
    g = np.bincount(groups,weights=abs(raw)**2)[groups]*strength/8
    if not np.any(g) or np.vdot(raw,raw).real<=1e-20:
        return b.copy()
    a = g/(2+g)
    c,s = np.cos(phase),np.sin(phase)
    den = np.where(a>0,a*c-1j*s,1.)
    result = b-2*a*c*b/den
    if mode:
        u = raw*angle if mode==2 else raw
        h = sum(abs(u)**2*(c-1j*a*s)/den)
        t = np.sqrt(a)/den
        result += 2*t*u*(sum(t*b*u.conj())/h)
    return result


def channels(w,j):
    idx,ell = w['labels'].T
    levels = w['orbitals']
    if idx[0]!=0 or np.count_nonzero(idx==0)!=1 or ell[0]!=j:
        raise ValueError('Missing unique ground entrance')
    l = levels[idx,0].astype(int)
    energy = levels[idx,2]
    kin = float(w['energy'])/es.HARTREE-(energy-levels[0,2])
    if (kin<=0).any() or np.any((l+ell-j)%2):
        raise ArithmeticError('Closed or incompatible channel')
    p = np.sqrt(kin*(2+kin/es.C**2))
    angle = (-1.)**((l+ell-j)//2)
    groups = [np.zeros(len(idx)-1,dtype=int)]
    for keys in [(l,ell),(l,ell,energy)]:
        groups.append(np.unique(np.stack(keys,axis=1)[1:],axis=0,return_inverse=True)[1].reshape(-1))
    return p[1:],angle[1:],groups


def scatter(packets,shape_id,law,rate):
    group,arc,sign,mode,spin = LAWS[law]
    shape = es.SHAPES[shape_id]
    length = shape.radius*(np.pi if arc else 1.)
    delta,release = {},{}
    for j,w in packets.items():
        p,angle,groups = channels(w,j)
        raw = w['outgoing'] @ es.port(shape,j)
        b = w['start']
        d = np.zeros_like(b)
        for s in range(2):
            if SPIN[spin,s]:
                d[s,1:] = direct(b[s,1:],raw[s,1:],angle,p*length+sign*np.pi/2,
                                 groups[group],mode,rate)-b[s,1:]
        if np.max(abs((abs(b+d)**2 - abs(b)**2).sum(axis=1))) > 1e-8:
            raise ArithmeticError('Unbalanced wave')
        delta[j] = d[None]
        release[j] = np.zeros_like(d.real)
    return delta,release
