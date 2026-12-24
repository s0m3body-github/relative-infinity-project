"""Audit detector axes against Hermans et al. 4TU v1, simulations.py, 15 ns conditional.
The transfer study is frozen. No fitting except the separately labelled Z replay.
"""
from functools import reduce
from itertools import product
import numpy as np
from rip_queue.science import evidence, verdict
from . import receiver, records
from .contacts import X,Y,Z,I

S = (X,Y,Z)
LABELS = ("X","-X","Y","-Y","Z","-Z")
READOUT = (((.99,.99),(.93,.995)), ((.98,.98),(.92,.99)))
H = (X+Z)/np.sqrt(2)
RY = (I-1j*Y)/np.sqrt(2)
# Controlled +/- X rotation of the first qubit with the second conjugated by Rx.
G = (np.eye(4)+1j*np.kron(X,Y))/np.sqrt(2)
CORRECTIONS = (X@RY.T, X@RY, Y@RY.T, Y@RY)


def kron(*args):
    return reduce(np.kron,args)


def apply(op,rho):
    return op@rho@op.conj().T


def pair(v):
    rho = (np.eye(4)+sum(c*np.kron(s,s) for s,c in zip(S,(v[0],v[1],-v[2]))))/4
    if np.linalg.eigvalsh(rho).min() < -1e-10:
        raise ValueError("unphysical aligned correlations")
    return rho


def source():
    """Conventional source control with the archive optical and preparation settings."""
    def emitted(a,b,p,q,phase,double,side):
        dark = 10*15e-9
        quiet = 1-dark
        one_dark = 2*dark*quiet
        both = a*b*(quiet**2*(1-side)*(p*(1-q)+q*(1-p))+
                    one_dark*(1-side)**2*(1-p)*(1-q))
        neither = (1-a)*(1-b)*one_dark
        left = a*(1-b)*(quiet**2*p+one_dark*(1-p))
        right = b*(1-a)*(quiet**2*q+one_dark*(1-q))
        # Two independent phase flips after conditioning on no sideband photon.
        flip = (1-side)*double/2/(1-side*double/2)
        coherence = np.sqrt(.90*left*right)*(1-2*flip)**2*np.exp(-np.radians(phase)**2/2)
        rho = np.diag([neither,left,right,both])
        rho[1,2] = rho[2,1] = coherence
        return rho/rho.trace()
    return (emitted(.07,.05,3.4e-4,5.1e-4,21,.06,.10),
            emitted(.05,.10,4.28e-4,2.4e-4,12,.08,.12))


def depolarize(rho,loss,side):
    return (1-.75*loss)*rho+loss/4*sum(apply(kron(P,I) if side==0 else kron(I,P),rho)
                                       for P in S)


def prob(actual,reported,fidelities):
    weight = 1.
    for a,b,table in zip(divmod(actual,2),divmod(reported,2),fidelities):
        weight *= table[a] if a==b else 1-table[a]
    return weight


def measure(rho,stage,selected,noise):
    # Contract over both measured qubits. First gate acts on Bob's stored and
    # communication qubits, second on Charlie's fresh input and stored qubit.
    last = 2 if stage==0 else 1
    rotated = apply(kron(I,G,np.eye(last)),rho).reshape(2,4,last,2,4,last)
    out = np.zeros((2*last,2*last),complex)
    for i,j in product(range(4),repeat=2):
        if selected and j%2:
            continue
        p = prob(i,j,READOUT[stage]) if noise else float(i==j)
        branch = rotated[:,i,:,:,i,:].reshape(out.shape)
        op = kron(I,CORRECTIONS[j]) if stage==0 else RY@CORRECTIONS[3-j]
        out += p*apply(op,branch)
    weight = out.trace().real
    if not 0 < weight <= 1+1e-12:
        raise ValueError("postselection mass")
    return out/weight,weight


def transfer(ab,bc,selected,noise,*,survival=None):
    if survival is not None and (not noise or not -1 <= survival <= 1):
        raise ValueError("invalid storage coherence")
    ab = apply(kron(I,H),ab)
    if noise:
        ab = depolarize(depolarize(ab,.12,1),.04,0)
        if survival is None:
            survival = np.exp(-(np.arange(1,1000)/5300)**1.1).mean()
        ab = ((1+survival)*ab+(1-survival)*apply(kron(I,Z),ab))/2
    ac,first = measure(kron(ab,bc),0,selected,noise)
    if noise:
        ac = depolarize(ac,.14,1)
    results,probs = [],[]
    for s,sign in product(S,(1,-1)):
        target = (I+sign*s)/2
        full = kron(ac,target).reshape((2,)*6).transpose(0,2,1,3,5,4).reshape(8,8)
        out,second = measure(full,1,selected,noise)
        results.append(np.trace(target@out).real*(.993 if noise else 1.))
        probs.append(first*second)
    return np.array(results),np.array(probs)


def scores(v):
    points = receiver.states()
    obs = receiver.gates()["15 ns"]
    avg = v.reshape(3,2).mean(axis=1)
    return dict(six={k: records.residual(x,points[k][1:]) for k,x in zip(LABELS,v)},
                pooled={k: records.residual(x,obs[k]) for k,x in
                        zip(("X","Y","Z","avg"),[*avg,np.mean(v)])})


def audit():
    rows = {}
    links = {"optical": source()}
    for a,b in [(None,None),*product((0,1),repeat=2)]:
        label = "aligned" if a is None else f"herald{a}{b}"
        links[label] = (pair(receiver.link("AB",a)),pair(receiver.link("BC",b)))
    for label,channel in links.items():
        bare,probability = transfer(*channel,True,False)
        gain = (receiver.gates()["15 ns"]["Z"][0]-.5)/(bare[4:].mean()-.5)
        noisy,success = transfer(*channel,True,True)
        rows[label] = dict(ideal=scores(bare),probability=probability.tolist(),z_gain=gain,
                           z_scaled=scores(.5+gain*(bare-.5)), apparatus=scores(noisy),
                           accepted=success.tolist())
    old = receiver.comparison()["tests"]["pooled_Z"]
    evidence("frame-check",dict(inputs=records.inputs(),rows=rows,
             original=dict(six=old["six"],pooled=old["gates"]["15 ns"]),
             optical_budget_fidelity=.695))
    verdict("diagnostic")


if __name__=="__main__":
    audit()
