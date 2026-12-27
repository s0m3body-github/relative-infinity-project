"""Operate on acquired binary records. Never use the slip or an origin label."""
from functools import lru_cache
from . import orbitshift as o


@lru_cache(None)
def wire(m,a):
    return tuple(i*a%m for i in range(m))


def turn(x,m,a):
    return o.permute(x,wire(m,a))


def alternatives(x,m,a,kind):
    y = turn(x,m,a)
    starts = (y,turn(y,m,m-1)) if kind=="mirror" else (y,)
    return {o.rotate(z,m,k) for k in range(m) for z in starts}


def pack(images,keys):
    """Find a largest list of centres whose rotation orbits are more than two apart."""
    labels = sorted(keys)
    clashes = []
    for a in labels:
        hit = 0
        for i,b in enumerate(labels):
            if any((images[a]^z).bit_count()<=2 for z in keys[b]):
                hit |= 1<<i
        clashes.append(hit)

    @lru_cache(None)
    def walk(bits):
        if not bits:
            return ()
        i = (bits & -bits).bit_length()-1
        take = (labels[i],)+walk(bits & ~clashes[i])
        if (bits & clashes[i]).bit_count()==1:
            return take
        leave = walk(bits ^ (1<<i))
        return take if len(take)>=len(leave) else leave

    return walk((1<<len(labels))-1)


def design(x,m,kind):
    keys = {}
    seen = set()
    for a in range(1,m):
        y = turn(x,m,a)
        if y not in seen:
            keys[a] = alternatives(x,m,a,kind)
            seen.update(keys[a])
    if kind!="damage":
        return tuple(keys)
    return pack({a:turn(x,m,a) for a in keys},keys)


def receive(first,second,m,menu,kind):
    hits = [i for i,a in enumerate(menu)
            if any((second^z).bit_count()<=int(kind=="damage")
                   for z in alternatives(first,m,a,kind))]
    return hits[0] if len(hits)==1 else None


def limit(histogram,total):
    """First deadline to reach seven bits on independent first words."""
    if sum(histogram.values())!=total:
        raise ValueError("unaccounted first words")
    alive = [1]+[0]*6
    scale = 1
    for blocks in range(1,101):
        old = sum(alive)/scale
        scale *= total
        nxt = [0]*7
        for i,count in enumerate(alive):
            for bits,n in histogram.items():
                if i+bits<7:
                    nxt[i+bits] += count*n
        alive = nxt
        if sum(alive)*100<=scale:
            return dict(blocks=blocks,prior=old,shortage=sum(alive)/scale)
    return None
