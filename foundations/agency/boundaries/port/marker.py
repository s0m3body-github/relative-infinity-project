"""A finite private preparation. Symbols 1 and 2 are left and right pulses."""
from itertools import product
from typing import NamedTuple

from . import wire, watch


class Plan(NamedTuple):
    length: int
    run: int
    slots: int
    steps: int
    low: int
    bits: int


def plan(h,r):
    if h<32 or h%2 or not 4<=r<=64:
        raise ValueError((h,r))
    length = ((256*r*h-1).bit_length()+1)//2
    run = ((4*length-1).bit_length()+1)//2
    stride = length+(length%2)
    a = (h-4)//stride
    j = (h-4)//(stride+2)
    return Plan(length,run,a,j,(r*j-1).bit_length(),(r*a-1).bit_length())


def code(q):
    words = []
    start = (3,)*q.run+(1,)
    for tail in product(range(4),repeat=q.length-len(start)):
        if tail[-1]==3 or any(tail[i:i+q.run]==(3,)*q.run for i in range(len(tail))):
            continue
        words.append(start+tail)
        if len(words)==1<<q.bits:
            return words
    raise ValueError("Insufficient words")


def flip(word):
    return tuple((0,2,1,3)[s] for s in word)


def separated(words):
    all_words = set(words)|{flip(x) for x in words}
    if len(all_words)!=2*len(words):
        return False
    for j in range(1,len(words[0])):
        heads = {w[:j] for w in all_words}
        if any(w[-j:] in heads for w in all_words):
            return False
    return True


def paired(word):
    return [(v&1,v>>1) for v in word]


def adverse(kind,h,q,words):
    """External preparation only. Independent of the actual seed index."""
    prefix = [wire.ZERO]*h
    for i,word in enumerate(words[:q.slots]):
        start = 4+i*(q.length+q.length%2)
        prefix[start:start+q.length] = paired(flip(word) if kind=="arms" else word)
    for i in (0,1):
        for pair in prefix[2+i::2]:
            prefix[i] = wire.plus(prefix[i],pair)
    return prefix


def scan(arrivals,pilots):
    """One local comparison per candidate tick, with one column per private word.

    Each entry gives the seed mask committing to that geometry and delay.
    """
    live = pilots[0][0]  # First pair is 11 in every lane.
    decisions = {}
    length = len(pilots)
    for s in range(4,len(arrivals)-length+1,2):
        for kind in watch.KINDS:
            hit = live
            for got,sent in zip(arrivals[s:s+length],pilots):
                a,b = wire.plus(got,watch.route(kind,sent))
                hit &= ~(a|b)
            if hit:
                decisions[kind,s] = hit
                live ^= hit
    return decisions


def solo(kind,n,prefix,word):
    """Independent scalar detector. No packed comparison gates or true delay input."""
    sent = paired(word)
    world = watch.prepare(kind,prefix)
    port = wire.Terminal()
    local = []
    for t,pair in enumerate(sent+[wire.ZERO]*n):
        drive,msg = port.react(world.incoming(),pair)
        world.step(drive)
        local.append(msg[0]+2*msg[1])
        s = t+1-len(word)
        if s>=4 and s%2==0:
            current = tuple(local[-len(word):])
            if current==word:
                return "arms",s
            if current==flip(word):
                return "through",s
    return None


def trial(kind,h,r):
    q = plan(h,r)
    words = code(q)
    flags = []
    if not separated(words):
        flags.append("overlap")
    if q.low>q.bits or q.slots>len(words)//2:
        flags.append("bound")
    ones = (1<<len(words))-1
    half = (1<<(len(words)//2))-1
    pilots = [(sum((s&1)<<i for i,s in enumerate(row)),
               sum((s>>1)<<i for i,s in enumerate(row))) for row in zip(*words)]
    other = "arms" if kind=="through" else "through"
    prefix = adverse(kind,h,q,words)
    layers = watch.prepare(kind,prefix).layers()
    prepared = tuple(tuple(ones*x for x in row) for row in layers)
    arrivals = wire.circuit(wire.World(kind,h,1,prepared),pilots+[wire.ZERO]*h)
    if arrivals[:h]!=[(ones*x,ones*y) for x,y in prefix]:
        flags.append("preparation")
    decisions = scan(arrivals,pilots)
    correct = decisions.get((kind,h),0)
    mistakes = (ones^correct).bit_count()
    fewer = (half & ~correct).bit_count()
    if mistakes*r>len(words) or fewer*r<=len(words)//2:
        flags.append("risk")
    expected = {(other,4+i*(q.length+q.length%2)):1<<i for i in range(q.slots)}
    expected[kind,h] = ones^((1<<q.slots)-1)
    if decisions!=expected:
        flags.append("exact first answers")
    for i in {0,q.slots-1,q.slots,len(words)-1}:
        answer = solo(kind,h,prefix,words[i])
        if not (decisions.get(answer,0)>>i)&1:
            flags.append(["scalar",i])
    # Even the earliest possible physical reply can arrive during emission.
    short = wire.circuit(wire.World(kind,4,1),pilots+[wire.ZERO]*4)
    bad = (scan(short,pilots).get((kind,4),0)^ones).bit_count()
    if bad:
        flags.append("short")
    return dict(h=h,r=r,kind=kind,**q._asdict(),seeds=len(words),mistakes=mistakes,
                fewer=fewer,short_flight=bad,flags=flags)
