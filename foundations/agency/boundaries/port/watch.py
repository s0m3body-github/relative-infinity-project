"""A causal stopping rule. Exact counting and adversarial preparations are separate."""
from collections import defaultdict
from itertools import product

from . import wire as w
from .learn import longer
from .learn_study import columns

KINDS = ("arms","through")
LEFT = (1,0)
RIGHT = (0,1)


def wait(s,r):
    """Risk at most 1/r. All operations on the clock are integer."""
    if s<4 or s%2 or r<3:
        raise ValueError((s,r))
    k = (s//2).bit_length()-1
    target = 5*r*(1<<k)*k*(k+1)
    return ((target-1).bit_length()+1)//2-1


def route(kind,pair):
    return pair if kind=="arms" else pair[::-1]


def listen(word,pilots,r,*,fixed=None):
    """Online. The only history required beyond the clock is local to the port."""
    history = []
    pending = []
    parity = [w.ZERO,w.ZERO]
    for t,(sample,sent) in enumerate(zip(word,pilots)):
        history.append(sent)
        if t>=4 and t%2==0:
            due = t+(wait(t,r) if fixed is None else fixed(t))
            if parity==[w.ZERO,w.ZERO]:
                pending.append(("arms",t,due))
            if all(a==b for a,b in parity):
                pending.append(("through",t,due))
        pending = [(g,s,d) for g,s,d in pending if sample==route(g,history[t-s])]
        if pending and pending[0][2]==t:
            return pending[0]
        parity[t%2] = w.plus(parity[t%2],sample)
    return None


def surviving(limit,delay):
    """Count all prefixes without a prior acceptance for the single pulse.

    State = XOR of even pairs, XOR of odd pairs, outstanding silence required.
    The true marker interrupts any earlier incomplete run of silence.
    """
    live = {(0,0,0):1}
    totals = {}
    for t in range(limit+1):
        m = delay(t) if t>=4 and t%2==0 else None
        if m is not None:
            totals[t] = {
                "arms":sum(c for (a,b,_),c in live.items() if not (a or b)),
                "through":sum(c for (a,b,_),c in live.items() if a in (0,3) and b in (0,3)),
            }
        nxt = defaultdict(int)
        for (a,b,z),c in live.items():
            for pair in range(4):
                left = z-1 if z and not pair else None
                if m is not None and ((pair==1 and a==b==0) or
                                      (pair==2 and a in (0,3) and b in (0,3))):
                    left = m
                if left==0:
                    continue  # First commitment. Remove this prefix permanently.
                nxt[(a if t%2 else a^pair,b^pair if t%2 else b,left or 0)] += c
        live = nxt
    return totals


def direct(kind,n,delay):
    """Small worlds. Exhaustive scalar trials including the actual return."""
    size = w.width(kind,n)
    pilots = [LEFT]+[w.ZERO]*(n+delay(n))
    count = 0
    for bits in product(range(2),repeat=2*size):
        world = w.World(kind,n,1,(bits[:size],bits[size:]))
        answer = listen(w.circuit(world,pilots),pilots,4,fixed=delay)
        count += answer==(kind,n,n+delay(n))
    return count


def inverse(left,right):
    """Reconstruct the initial layers of a through path from its arrival prefix."""
    old,now = [0,left[0]],[]
    n = len(left)
    for j in range(1,n):
        now.append(left[j]^old[j-1])
        old.append(now[-1]^right[n-j])
    if old[n] or old[n-1]!=right[0]:
        raise ValueError("Inconsistent through parities")
    return old[1:-1],now


def prepare(kind,word):
    """External bench only. Realize even prefixes of exactly the flight time."""
    left,right = zip(*word)
    n = len(word)
    if kind=="arms":
        a,b = inverse(left,left),inverse(right,right)
        d = n//2
        if any(layer[d-1] for layer in (*a,*b)):
            raise ValueError("Inconsistent arm parities")
        seed = [x[:d-1]+y[d:] for x,y in zip(a,b)]
    else:
        seed = inverse(left,right)
    return w.World(kind,n,1,tuple(map(tuple,seed)))


def misleading(n,first):
    """Unilateral false markers, including clustered and nearly finished ones."""
    word = [w.ZERO]*n
    if first:
        for i in range(first,n-2,4):
            word[i] = LEFT
            word[i+2] = LEFT
        # Put the last two samples on the zero parity subspace.
        for j in (0,1):
            word[n-2+j] = w.ZERO
            for z in word[j:n-2:2]:
                word[n-2+j] = w.plus(word[n-2+j],z)
    return word


def private(kind,n,r,first):
    """All private tapes up to the longest comparison. One common exterior."""
    m = wait(n,r)
    size = 4**m
    mask = (1<<size)-1
    pairs = tuple(columns(2*m))
    pilots = [(mask,0)]+list(zip(pairs[::2],pairs[1::2]))+[w.ZERO]*n
    word = misleading(n,first)
    seed = tuple(tuple(mask*x for x in line) for line in prepare(kind,word).layers())
    data = w.circuit(w.World(kind,n,1,seed),pilots)
    flags = []
    if data[:n]!=[(mask*a,mask*b) for a,b in word]:
        flags.append("prepared prefix")
    errors = candidates = cross = 0
    parity = [w.ZERO,w.ZERO]
    for s,sample in enumerate(word+[route(kind,LEFT)]):
        if s>=4 and s%2==0:
            for g in KINDS:
                if sample!=route(g,LEFT) or any(x!=y or (g=="arms" and x) for x,y in parity):
                    continue
                match = mask
                for j in range(wait(s,r)+1):
                    a,b = w.plus(data[s+j],route(g,pilots[j]))
                    match &= mask^(a|b)
                if s==n:
                    if match!=mask:
                        flags.append("late")
                else:
                    if match.bit_count()*4**wait(s,r)!=size:
                        flags.append(["match",s])
                    candidates += 1
                    cross += int(s+wait(s,r)>=n)
                    errors |= match
        parity[s%2] = w.plus(parity[s%2],sample)
    if errors.bit_count()*r>size:
        flags.append("risk")
    # Cross-check representative tapes against the scalar online listener.
    for i in set((0,size-1,size//3,(errors & -errors).bit_length()-1)):
        if i<0:
            continue
        def lane(z):
            return [((x>>i)&1,(y>>i)&1) for x,y in z]
        reply = listen(lane(data),lane(pilots),r)
        if (reply!=(kind,n,n+m))!=bool((errors>>i)&1):
            flags.append(["listener",i])
    return dict(n=n,kind=kind,r=r,first=first,extra=m,earlier=candidates,cross=cross,
                tapes=size,errors=errors.bit_count(),flags=flags)


def roster(r):
    """One through path against a lottery of 16 period-two probe generators."""
    tapes = [[(i&1,(i>>1)&1),(i>>2&1,i>>3)] for i in range(16)]
    prefix = [w.ZERO]*4
    for tape in tapes:
        if len(prefix)%2:
            prefix.append(w.ZERO)
        for j in (0,1):
            parity = w.ZERO
            for z in prefix[j::2]:
                parity = w.plus(parity,z)
            prefix.append(parity)
        m = wait(len(prefix),r)
        prefix.append(LEFT)
        prefix.extend(tape[j%2] for j in range(m))
    n = 2*(len(prefix)+2)
    responses = []
    for tape in tapes:
        pilots = [LEFT]+[tape[j%2] for j in range(n+wait(n,r))]
        data = w.circuit(longer("through",prefix),pilots)
        responses.append(listen(data,pilots,r))
    wrong = sum(z is not None and z[1]<n for z in responses)
    return dict(n=n,wrong=wrong,responses=responses,flags=[] if wrong==16 else ["roster"])
