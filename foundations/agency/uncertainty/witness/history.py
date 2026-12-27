"""Minimum support of a physical Pauli reading on emitted working spins."""
from functools import lru_cache
from quantum.energy_exchange.assembly.memory.transfer import handoff as h, passage as p

EDGES = h.route()[0]
ZERO = "IIII"


def targets(axis):
    return ("IXXX","XIII",11) if axis=="P" else (axis+"III",axis+"III",12)


@lru_cache(None)
def visit(word,site,d):
    # The outgoing address spin starts in -Y. Conjugate the current product
    # and optionally its -Y stabilizer through the controlled phase.
    x,z = p.XZ[word[site]]
    u,b = z^d,d^x
    phase = (x*z+d+2*x*d-x*u-d*b+2*d)%4
    if phase%2:
        raise ArithmeticError
    return word[:site]+p.AXIS[x,u]+word[site+1:],p.AXIS[d,b],1-phase


@lru_cache(None)
def contact(word,edge):
    return p.push(word,(edge,))


def path(start,end,access,laps,early=False,read="all"):
    # t numbers the meeting, not the lap. At a tie keep the first found path.
    candidates = {start:((),1)}
    for t,edge in enumerate(EDGES*laps,1):
        after = {}
        for old,(prior,sign) in candidates.items():
            phase,new = contact(old,edge)
            after[new] = (prior,phase*sign)
        for site in edge:
            available = bool(access>>site&1)
            candidates,source = {},after
            for old,(prior,sign) in source.items():
                for d in (0,1) if available and read!="address" else (0,):
                    new,axis,phase = visit(old,site,d)
                    if axis!="I" and (not available or axis not in read and read not in ("all","address")):
                        continue
                    length = len(prior)+int(axis!="I")
                    if new in candidates and len(candidates[new][0])<=length:
                        continue
                    ops = prior if axis=="I" else prior+((t,site,axis),)
                    candidates[new] = (ops,phase*sign)
            after = candidates
        if not candidates or (early and end==ZERO and end in candidates):
            break
    if end not in candidates:
        return None
    ops,sign = candidates[end]
    return dict(word=ops,sign=sign,count=len(ops),last=max((k for k,i,a in ops),default=0))


def contract(start,end,access,laps,read="all"):
    """Independent affine span check by binary elimination on whole trajectories.

    Each new record has one unknown initial -Y stabilizer exponent. Represent
    an affine bit by a Python integer with the constant term at position zero.
    """
    constraints = {}
    n = 0

    def impose(v):
        while v>1:
            k = v.bit_length()
            if k not in constraints:
                constraints[k] = v
                return True
            v ^= constraints[k]
        return not v

    site = list(map(p.XZ.get,start))
    for k,(i,j) in enumerate(EDGES*laps,1):
        (x,z),(y,w) = site[i],site[j]
        site[i],site[j] = (x^y^z,z^y),(y^x^w,w^x)
        for l in (i,j):
            x,z = site[l]
            n += 1
            d = 1<<n
            if not access>>l&1:
                if not impose(d) or not impose(x):
                    return False
            elif read=="address" and not impose(d):
                return False
            site[l] = (x,z^d)
    return all(impose(a^b) for current,w in zip(site,end)
               for a,b in zip(current,p.XZ[w]))


def meet(left,right):
    a = {(t,i):w for t,i,w in left["word"]}
    return [(t,i) for t,i,w in right["word"] if (t,i) in a and a[t,i]!=w]
