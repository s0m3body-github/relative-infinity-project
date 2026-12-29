"""Plant and observer interfaces. A frame stores A in bit one and B in bit zero."""
from .ports import aligned


def step(gate,x,d,line,emission,command=0):
    """Advance the right copy through d cells. Bit zero leaves first."""
    if d:
        old = line & 1
        line = (line >> 1) | (emission << (d-1))
    else:
        old = emission
    return gate[x] ^ (2*emission + old) ^ command, line


def run(gate,inputs,d,word):
    line = word & ((1<<d)-1)
    records = []
    for t,x in enumerate(inputs):
        y,line = step(gate,x,d,line,(word >> (d+t)) & 1)
        records.append(y)
    return records,line


def no_command(gate,length):
    paths = set()
    for word in range(1<<(length+1)):
        line,m = word & 1,0
        path = []
        for t in range(length):
            m,line = step(gate,m,1,line,(word >> (1+t)) & 1)
            path.append(m)
        paths.add(tuple(path))
    return paths


def fixed(d):
    if d<1:
        raise ValueError("use a positive delay")
    if d==1:
        return (0,1,0,2,0)
    if d==2:
        return (0,0,1,2,0,0)
    if d==3:
        return (0,0,2,1,2,0,0)
    return (0,1,0,2)+(0,)*(d-4)+(1,0,2,0)


def read(records,d):
    """A controller has only returned bits, its clock and its fixed schedule."""
    return sum(((records[t]>>1) ^ (records[t+d]&1)) << t
               for t in range(len(records)-d))


def signature(gate,inputs,d):
    return sum(((gate[x]>>1) ^ (gate[y]&1)) << t
               for t,(x,y) in enumerate(zip(inputs,inputs[d:])))


def codes(inputs,d):
    return tuple(signature(g,inputs,d) for g in aligned())


def recover(book,seen):
    distances = [(seen^entry).bit_count() for entry in book]
    nearest = min(distances)
    if distances.count(nearest)==1:
        return aligned()[distances.index(nearest)]
    return None


def correction(learned,x):
    return learned[x]^x
