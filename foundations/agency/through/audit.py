"""Check the frozen observation score from integer IEEE-754 fields."""
from collections import Counter
from math import fsum, log2
from struct import iter_unpack


def binary32(raw):
    exponent = raw >> 23 & 255
    fraction = raw & 0x7fffff
    if exponent == 255:
        raise ValueError("nonfinite")
    size = ((fraction + (1<<23)) << (exponent-1)) if exponent else fraction
    return -size if raw >> 31 else size


def linkage(archive, usable, expected):
    def indices(keys, kind):
        return {k[-1] for k in keys if k[:-1]==kind}
    runs = indices(archive,"sed2")
    if (runs != indices(archive,"sed") or runs != indices(usable,"sed2")
            or len(runs)!=expected):
        return {}
    # Re-key the valid pre-awakening values for the control-list comparison.
    return {"sed"+i:usable["sed2"+i] for i in runs}


def heldout(x, y, shifted):
    folds = []
    for target,other in zip(x,y,strict=True):
        offset = len(other)//4 if shifted else 0
        triples = [(target[t-2]*2+target[t-1],other[(t-1+offset)%len(other)],target[t])
                   for t in range(2,len(target))]
        folds.append(triples)
    gains = []
    for train,test in (folds,folds[::-1]):
        counts = Counter(train)
        for k,r,out in test:
            correct,wrong = counts[k,r,out],counts[k,r,1-out]
            yes = correct+counts[k,1-r,out]
            no = wrong+counts[k,1-r,1-out]
            ratio = ((2*correct+1)*(yes+no+1))/((2*yes+1)*(correct+wrong+1))
            gains.append(log2(ratio))
    return fsum(gains)/len(gains)


def inspect(data):
    try:
        cols = [[binary32(i) for i, in iter_unpack("<I",data[t:t+400000])]
                for t in range(0,len(data),400000)]
    except ValueError:
        return "nonfinite"
    if any(max(c)==min(c) for c in cols):
        return "flat channel"
    answers = {}
    for ms in (20,40):
        width = 5*ms
        leads = []
        for u,v in (cols[:2],cols[2:]):
            blocks = [sum(u[i:i+width])-sum(v[i:i+width]) for i in range(0,len(u),width)]
            half = len(blocks)//2
            signals = [[int(b>a) for a,b in zip(part,part[1:])]
                       for part in (blocks[:half],blocks[half:])]
            if len(set(signals[0]+signals[1]))==1:
                return "constant signs"
            leads.append(signals)
        f,p = leads
        a,b = heldout(p,f,0),heldout(f,p,0)
        answers[str(ms)] = dict(fp=a, pf=b, adjusted_fp=a-heldout(p,f,1),
                                adjusted_pf=b-heldout(f,p,1))
    return answers
