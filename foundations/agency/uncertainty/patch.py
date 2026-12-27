"""One causal triangle. Unknown stationary rule. One visible binary coordinate."""
import numpy as np


def read(rows, n, shared=True):
    """Emit the parent triple and current output from the local contact.

    At tick t a pulse travels right for t hops. Each destination retains
    the union of the masks. The reader samples one destination per tick.
    """
    ports = [0]*n
    local = [0]*n
    moving = []
    observed = 0
    previous = 0
    for tick in range(n):
        if 0 < tick < len(rows):
            for i in range(1,n-1):
                key = (previous>>(i-1)) & 7
                answer = (rows[tick]>>i) & 1
                local[i] |= 1<<(key+8*answer)
                # The left edge cannot yet have influenced this output.
                if i>=tick:
                    record = local[i]
                    if not shared:
                        record = 257 if record & (record>>8) else 0
                    moving.append((i,tick,record))
        if tick<len(rows):
            previous = rows[tick]
        lane = []
        for i,left,record in moving:
            if left==0:
                ports[i] |= record
            elif i+1<n:
                lane.append((i+1,left-1,record))
        moving = lane
        observed |= ports[tick]
    return not bool(observed & (observed>>8))


def cells(n):
    return (n+1)**2//4


def unpack(n, word):
    rows = []
    for t in range((n+1)//2):
        width = n-2*t
        rows.append((word&((1<<width)-1))<<t)
        word >>= width
    return rows


def usage(n, first, stop):
    """All 256 rules at once. Count initial row and rule pairs by used entries."""
    counts = [0]*9
    weights = np.array([j.bit_count() for j in range(256)])
    rules = np.arange(256,dtype=np.uint32)[:,None]
    for begin in range(first,stop,512):
        row = np.arange(begin,min(stop,begin+512),dtype=np.uint32)[None,:]
        used = np.zeros((256,row.size),dtype=np.uint32)
        for t in range(1,(n+1)//2):
            nxt = np.zeros_like(used)
            for i in range(t,n-t):
                key = (row>>(i-1))&7
                used |= 1<<key
                nxt |= ((rules>>key)&1)<<i
            row = nxt
        for j,c in enumerate(np.bincount(weights[used.ravel()])):
            counts[j] += int(c)
    return counts


def allowed(n):
    return sum(c<<j for j,c in enumerate(usage(n,0,1<<n)))//256


def alternatives(n, rows):
    """Independent set intersection over all 256 rules consistent with each triple."""
    possibilities = (1<<256)-1
    for t in range(1,len(rows)):
        for i in range(t,n-t):
            k = (rows[t-1]>>(i-1))&7
            v = (rows[t]>>i)&1
            possibilities &= ACCEPT[k,v]
    return possibilities.bit_count()


ACCEPT = {(k,v):sum(1<<j for j in range(256) if (j>>k)&1==v)
          for k in range(8) for v in range(2)}


def boundary(n, rule, start, noise):
    """Adversarial outside contacts and a known deterministic interior."""
    rows = [start]
    for t in range(1,(n+1)//2):
        extended = 2*rows[-1] + (noise&t&1) + ((noise&(t+1)&1)<<(n+1))
        rows.append(sum(((rule >> ((extended>>i)&7))&1)<<i for i in range(n)))
    return rows
