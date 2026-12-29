"""Count changed channels using their reference partners and a finite movable pointer."""
from functools import lru_cache
from math import cos,pi,sqrt,fsum
import numpy as np

I = np.eye(2)
P = (I+1j*I[::-1])/sqrt(2)
BELL = I.ravel()/sqrt(2)


@lru_cache(None)
def counts(n):
    t = 1
    row = []
    for i in range(n+1):
        row.append(t/(1<<n))
        t = t*(n-i)//(i+1)
    return np.array(row)


def pointer(b,kind="sine"):
    j = np.arange(2*b+1)
    w = np.sin(pi*(j+1)/(2*b+2))
    if kind=="alternating":
        w *= (-1.)**j
    if kind=="flat":
        w[:] = 1
    return w/np.linalg.norm(w)


def score(n,w):
    # The average over two independent fair counts factors as a convolution.
    z = np.convolve(counts(n),w)
    edge = float(w[1:]@w[:-1])
    # For normalized finite pointers ||w - shift(w)||² = 2(1 - edge).
    # Evaluate the distance directly before multiplying by n.
    distance2 = fsum(np.diff(w,prepend=0.,append=0.)**2)
    cat = float((1+w[n:]@w[:-n])/2) if n else 1.
    return dict(edge=edge,local=(1+edge)/2,joint=float(z@z),
                cat=cat,floor=max(0.,1-n*distance2/4))


def comparison(n,w):
    # A second method uses the difference of two binomials.
    s = counts(2*n)
    a = len(w)
    r = np.correlate(w,w,"full")[a-1:][:n+1]
    direct = s[n]*r[0]+2*s[n+1:n+len(r)]@r[1:]
    return float(direct)


def binary(n):
    # Different one-bit reports on the same histories.
    def record(label):
        bits = [label(i) for i in range(n+1)]
        p = sum(w for w,x in zip(counts(n),bits) if x)
        same = sum(w for i,w in enumerate(counts(n-1)) if bits[i]==bits[i+1])
        return dict(joint=float(p*p+(1-p)**2),edge=float(same))
    return record(lambda i:2*i>n),record(lambda i:i%2)


def physical(n,b,shape):
    """Propagate every signal and reference amplitude, without a count register."""
    w = pointer(b,shape)
    meter = np.pad(w,(0,n))
    state = meter
    for _ in range(n):
        state = np.kron(BELL,state)
    state = state.reshape((4,)*n+(len(meter),))
    for j in range(n):
        # Rotate the signal half. Move the pointer on 01 or 10 only.
        view = np.moveaxis(state,j,0)
        view = np.tensordot(np.kron(I,P),view,axes=1)
        view[1:3] = np.roll(view[1:3],1,axis=-1)
        state = np.moveaxis(view,0,j)
    # The two-site parity can be computed and uncomputed reversibly.
    for j in range(n):
        view = np.moveaxis(state,j,0)
        state = np.moveaxis(np.tensordot(np.kron(I,P.conj().T),view,axes=1),0,j)
    local = np.tensordot(BELL,state,axes=1)
    one = float(np.vdot(local,local).real)
    joint = state
    for _ in range(n):
        joint = np.tensordot(BELL,joint,axes=1)
    all_ok = float(np.vdot(joint,joint).real)
    goal = score(n,w)
    return dict(local=one,joint=all_ok,
                error=max(abs(one-goal["local"]),abs(all_ok-goal["joint"])))


def chain(n,b):
    # A general certificate for support of at most 2b+1 counts per outcome.
    return min(1.,cos(pi/(2*b+2))/cos(pi/(n+2)))


def scan(n,b,seed):
    rows = {}
    worst = 0.
    for name in ("sine","flat","alternating"):
        w = pointer(b,name)
        slot = score(n,w)
        rows[name] = slot
        worst = max(worst,abs(comparison(n,w)-slot["joint"]),slot["floor"]-slot["joint"],
                    slot["edge"]-chain(n,b))
    # General count-dependent meters, including asymmetric and signed amplitudes.
    # A tridiagonal witness is checked on every output column.
    checks = 0
    if n<=128:
        rng = np.random.default_rng(seed)
        q = np.sin(np.arange(1,n+2)*pi/(n+2))[:,None]
        for _ in range(32):
            amp = rng.normal(size=(n+1,len(w)))
            amp /= np.linalg.norm(amp,axis=1)[:,None]
            mat = np.array([np.pad(row,(i,n-i)) for i,row in enumerate(amp)])
            weighted = mat*q
            test = np.sum(weighted[1:]*weighted[:-1],axis=0)
            cap = cos(pi/(len(w)+1))*np.sum(weighted**2,axis=0)
            least = np.sum(mat[1:]*mat[:-1],axis=1).min()
            worst = max(worst,float((test-cap).max()),float(least)-chain(n,b))
            checks += 1
    worst = max(worst,abs(rows["sine"]["edge"]-cos(pi/(2*b+2))))
    verify = []
    if n<=5:
        for name in rows:
            verify.append(physical(n,b,name))
        worst = max(worst,*(s["error"] for s in verify))
    return dict(flags=[] if worst<1e-10 else ["pointer"],n=n,b=b,
                ceiling=chain(n,b),rows=rows,bits=binary(n if n%2 else n-1),
                physical=verify,error=worst,checks=checks)
