"""Use one parity at the observer to exclude adjacent false messages."""
from collections import Counter
from itertools import product

from . import wire, watch, marker


def run_size(length):
    return ((2*length-1).bit_length()+1)//2


def supply(length,k):
    """Independently count tails by automaton state (run length, parity)."""
    counts = {(0,int(k%2==0)):1}  # Orientation symbol at k is unilateral.
    for j in range(k+1,length):
        new = Counter()
        for (z,p),count in counts.items():
            new[0,p] += count
            new[0,p^int(j%2==0)] += 2*count
            if z+1<k and j<length-1:
                new[z+1,p] += count
        counts = new
    return counts[0,1]


def book(q):
    k = run_size(q.length)
    start = (3,)*k+(1,)
    words = []
    for tail in product(range(4),repeat=q.length-len(start)):
        if tail[-1]==3 or any(tail[i:i+k]==(3,)*k for i in range(len(tail))):
            continue
        word = start+tail
        if sum(symbol in (1,2) for symbol in word[::2])%2:
            words.append(word)
        if len(words)==1<<q.low:
            return words
    raise ValueError("Insufficient words")


def packed_history(kind,prefix,pilots):
    # The same layer values in all lanes. Only the local pilots differ.
    seed = watch.prepare(kind,prefix).layers()
    ones = pilots[0][0]
    prepared = tuple(tuple(ones*x for x in row) for row in seed)
    world = wire.World(kind,len(prefix),1,prepared)
    data = wire.circuit(world,pilots+[wire.ZERO]*len(prefix))
    if data[:len(prefix)]!=[(ones*x,ones*y) for x,y in prefix]:
        raise ValueError("Realized preparation differs")
    return data


def scan(data,pilots):
    """At the end of the rolling window keep parity only before its start."""
    live = pilots[0][0]
    out = {}
    check = 0
    for s in range(0,len(data)-len(pilots)+1,2):
        if s>=4:
            for g in watch.KINDS:
                hit = live & ~check
                for sample,pilot in zip(data[s:s+len(pilots)],pilots):
                    x,y = wire.plus(sample,watch.route(g,pilot))
                    hit &= ~(x|y)
                if hit:
                    out[g,s] = hit
                    live ^= hit
        check ^= wire.pool(data[s])
    return out


def plant(kind,h,q,words):
    prefix = [wire.ZERO]*h
    stride = q.length+q.length%2+2
    for i,word in enumerate(words[:q.steps]):
        start = 4+i*stride
        pairs = marker.paired(marker.flip(word) if kind=="arms" else word)
        prefix[start:start+q.length] = pairs
        for j in (0,1):
            for pair in pairs[j::2]:
                index = start+stride-2+j
                prefix[index] = wire.plus(prefix[index],pair)
    return prefix


def solo(kind,prefix,word):
    world = watch.prepare(kind,prefix)
    port = wire.Terminal()
    local = []
    for pair in marker.paired(word)+[wire.ZERO]*len(prefix):
        drive,msg = port.react(world.incoming(),pair)
        world.step(drive)
        local.append(msg[0]+2*msg[1])
        s = len(local)-len(word)
        if s>=4 and s%2==0 and sum(v in (1,2) for v in local[:s:2])%2==0:
            current = tuple(local[s:])
            if current==word:
                return "arms",s
            if current==marker.flip(word):
                return "through",s
    return None


def trial(kind,h,r):
    q = marker.plan(h,r)
    k = run_size(q.length)
    words = book(q)
    capacity = supply(q.length,k)
    flags = []
    if not marker.separated(words) or capacity<len(words) or 128*q.length*capacity<4**q.length:
        flags.append("word count")
    if len(words)!=1<<q.low or len(words)<q.slots:
        flags.append("size")
    pilots = [(sum((s&1)<<i for i,s in enumerate(row)),
               sum((s>>1)<<i for i,s in enumerate(row))) for row in zip(*words)]
    ones = (1<<len(words))-1
    half = (1<<(len(words)//2))-1
    prefix = plant(kind,h,q,words)
    decisions = scan(packed_history(kind,prefix,pilots),pilots)
    other = "arms" if kind=="through" else "through"
    stride = q.length+q.length%2+2
    expected = {(other,4+i*stride):1<<i for i in range(q.steps)}
    expected[kind,h] = ones^((1<<q.steps)-1)
    if decisions!=expected:
        flags.append("first decisions")
    correct = decisions.get((kind,h),0)
    mistakes = (ones^correct).bit_count()
    fewer = (half & ~correct).bit_count()
    if mistakes*r>len(words) or fewer*r<=len(words)//2:
        flags.append("risk")
    for i in {0,q.steps-1,q.steps,len(words)-1}:
        answer = solo(kind,prefix,words[i])
        if not (decisions.get(answer,0)>>i)&1:
            flags.append(["scalar",i])
    # Same private words and same tightly packed exterior for both instruments.
    dense = packed_history(kind,marker.adverse(kind,h,q,words),pilots)
    unguarded = (ones^marker.scan(dense,pilots).get((kind,h),0)).bit_count()
    guarded = (ones^scan(dense,pilots).get((kind,h),0)).bit_count()
    if unguarded!=q.slots or guarded>q.steps or (unguarded*r>len(words))!=(q.low<q.bits):
        flags.append("dense")
    if scan(packed_history(kind,[wire.ZERO]*4,pilots),pilots)!={(kind,4):ones}:
        flags.append("early flight")
    return dict(h=h,r=r,kind=kind,length=q.length,run=k,steps=q.steps,capacity=capacity,
                original=q.bits,bits=q.low,seeds=len(words),mistakes=mistakes,fewer=fewer,
                unguarded=unguarded,guarded=guarded,flags=flags)
