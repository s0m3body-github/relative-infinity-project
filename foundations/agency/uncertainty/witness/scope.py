"""Access to weak records. A joint optimum and a physically smaller read."""
from functools import lru_cache
from math import sqrt,pi
import numpy as np
from . import local, readout as r
from .readout import q
from quantum.energy_exchange.assembly.memory.transfer.repair import flight


def spectrum(a):
    w,v = np.linalg.eigh((a+a.conj().T)/2)
    return w,v


def norm(a):
    return float(sum(abs(np.linalg.eigvalsh((a+a.conj().T)/2))))


def late(states):
    # Last two registers from a uniformly mixed incoming spin. The next
    # encounter rotates the previous Z basis into the Y basis.
    u,v = states.T
    c = np.vdot(v,u)
    a = np.outer(u,u.conj())
    b = np.outer(v,v.conj())
    cross = np.outer(u,v.conj())
    d = norm(a-b)/2
    exact = [d*sqrt(max(0.,1-x*x)) for x in (c.real,c.imag,0.)]
    rot = (q.I-1j*q.X)/sqrt(2)
    rho = np.zeros((128,128),complex)
    for j in range(2):
        wave = np.concatenate([rot[k,j]*np.kron(states[:,j],states[:,k]) for k in range(2)])
        rho += np.outer(wave,wave.conj())/2
    worst = 0.
    product = []
    for axis,mat,formula in zip("XYZ",(1j*(cross-cross.conj().T),-cross-cross.conj().T,a-b),exact):
        diff = np.einsum("ab,brat->rt",q.P[axis],rho.reshape(2,64,2,64))
        settings = [(a-b) if axis!="Z" else np.eye(8),mat]
        pair = []
        for op in settings:
            w,vectors = spectrum(op)
            pair.append((vectors*np.where(w<0,-1.,1.))@vectors.conj().T)
        bias = float(np.trace(q.tensor(*pair)@diff).real)
        product.append(bias)
        worst = max(worst,abs(norm(diff)-formula),abs(bias-formula),np.linalg.norm(diff.diagonal()))
    return product,float(worst)


@lru_cache(None)
def free(edge):
    u = r.gate(edge)
    return np.kron(u,u.conj())


def choi(states,n):
    # Map rows are output indices, columns are input indices.
    channel = np.eye(256)
    idx = np.arange(16)
    cuts = {}
    for i in range(4):
        bit = idx>>(3-i)&1
        table = (states.conj().T@states).T
        cuts[i] = table[bit[:,None],bit[None,:]].reshape(-1)
    for edge in r.EDGES:
        channel = free(edge)@channel
        channel *= (cuts[edge[0]]*cuts[edge[1]])[:,None]
    entire = np.linalg.matrix_power(channel,n)
    return entire.reshape(16,16,16,16).transpose(2,0,3,1).reshape(256,256)/16


def independent(states,n):
    # Different contraction. Use only the logical coherence and signed path
    # weights. Propagate a full operator basis by the adjoint one-lap map.
    c = np.vdot(states[:,1],states[:,0])
    x = np.arange(16)
    maps = []
    for i in range(4):
        bit = x>>(3-i)&1
        d = bit[:,None]-bit[None,:]
        maps.append(np.where(d==0,1.,np.where(d==1,c,np.conj(c))))
    ops = np.eye(256,dtype=complex).reshape(256,16,16)
    for e in reversed(r.EDGES):
        u = r.gate(e)
        ops = u.conj().T@(ops*(maps[e[0]]*maps[e[1]]))@u
    out = np.linalg.matrix_power(ops.reshape(256,256).conj(),n)
    return out.reshape(16,16,16,16).transpose(2,0,3,1).reshape(256,256)/16


def assess(kind,t,n):
    states,_ = local.physical([t]*7 if kind=="uniform" else [pi,t]+[0]*5)
    states /= np.linalg.norm(states,axis=0)
    c = np.vdot(states[:,1],states[:,0])
    two,err = late(states)
    rho = choi(states,n)
    other = independent(states,n)
    w,v = spectrum(rho)
    root = (v*np.sqrt(w.clip(min=0)))@v.conj().T
    aux = np.sqrt(w.clip(min=0))[:,None]*v.conj().T
    bell = float(np.trace(q.reduced(rho,[0,4])@q.BELL).real)
    err = max(err,np.linalg.norm(rho-other),np.linalg.norm(root@root-rho),abs(sum(w)-1))
    contrasts = {}
    for tag in ("initial","final"):
        scores = []
        for axis in "XYZ":
            p = q.word(axis+"III")
            op = np.kron(p.T,np.eye(16)) if tag=="initial" else np.kron(np.eye(16),p)
            bias = norm(root@op@root)
            err = max(err,abs(bias-norm(aux@op@aux.conj().T)))
            scores.append(bias)
        contrasts[tag] = scores
    if n==12:
        err = max(err,abs(bell-flight.dense(c)[0]))
    excess = max(a-b for a,b in zip(two,contrasts["final"]))
    single = norm(states@q.Z@states.conj().T)/2
    # Repeated access without an intervening spin change. Ideal optimal read
    # of the coherent records, or one supplied symmetric sign decision per visit.
    repeats = {}
    for count in (1,3,9,27,81):
        from math import comb
        p = (1+single)/2
        score = sum(comb(count,k)*p**k*(1-p)**(count-k) for k in range(count//2+1,count+1))
        repeats[str(count)] = [sqrt(max(0.,1-abs(c)**(2*count))),2*score-1]
    return dict(flags=[] if err<1e-9 and excess<1e-6 else ["compression"],kind=kind,t=t,laps=n,
                error=float(err),late=two,bell=bell,ell=[float(c.real),float(c.imag)],repeats=repeats,
                min_eigenvalue=float(min(w)),rank_above_1e_12=int((w>1e-12).sum()),**contrasts)


def small(t):
    # Store every raw address for a pair of blocks at a single collision.
    states,_ = local.physical([t]*7)
    a = np.kron(states,states)
    waves = (a[:,:,None]*q.gate()[None,:,:]).reshape(64,16)/2
    outside = waves.conj().T@waves
    w,v = spectrum(outside)
    root = (v*np.sqrt(w.clip(min=0)))@v.conj().T
    deviations = []
    for axis in "XYZ":
        marker = q.word(axis+"I")
        for op in (np.kron(np.eye(4),marker.T),np.kron(marker,np.eye(4))):
            direct = waves@op@waves.conj().T
            deviations.append(abs(norm(direct)-norm(root@op@root)))
    return dict(flags=[] if max(deviations)<1e-6 else ["raw"],error=max(deviations))
