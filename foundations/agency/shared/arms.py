"""Declared physical fanout, intervention, receiver and feedback register."""
from itertools import product


def step(gate, old, command, emitted, mask, route="loop", *, n=4):
    # First tick, local copies and inverters. Second tick, receiver and display.
    delivered = (((1 << n)-1) * emitted) ^ mask
    y = old ^ command ^ gate(delivered)
    return (old if route=="hold" else y), (0 if route=="silent" else y)


def majority(n,omit):
    enabled = ((1<<n)-1) ^ (1<<omit)
    return lambda word: int((word & enabled).bit_count() >= n//2)


def support(gate):
    return sum(bit for bit in (1,2,4,8)
               if any(gate(z)!=gate(z^bit) for z in range(16)))


def increasing(gate):
    return all(gate(z)<=gate(z|bit) for bit in (1,2,4,8) for z in range(16))


def signature(gate,radius):
    # Read through the physical register at M=u=0, sorted by delivered word.
    values = {}
    for mask in range(16):
        if mask.bit_count()<=radius:
            for b in (0,1):
                y,_ = step(gate,0,0,b,mask)
                z = 15*b ^ mask
                if values.setdefault(z,y)!=y:
                    raise ArithmeticError("inconsistent readout")
    return tuple(values[z] for z in sorted(values))


def classify(code):
    """One full observational class for single-arm edits."""
    supports, increasing_supports, menus = set(),set(),[set() for _ in range(3)]
    monotone = 0
    for middle in range(64):
        table = [0]*16
        table[15] = 1
        for weight,answers in ((1,code),(2,middle)):
            indices = [z for z in range(1,15) if min(z.bit_count(),4-z.bit_count())==weight]
            for i,z in enumerate(indices):
                table[z] = answers >> i & 1
        f = table.__getitem__
        active = support(f)
        supports.add(active)
        if increasing(f):
            monotone += 1
            increasing_supports.add(active)
        for radius,seen in enumerate(menus):
            seen.add(signature(f,radius))
        # Coupling on the actual emitted bit covers both fresh and sealed laws.
        for m,u,b in product(range(2),repeat=3):
            y = m ^ u ^ b
            for route,expected in (("loop",(y,y)),("hold",(m,y)),("silent",(y,0))):
                if step(f,m,u,b,0,route)!=expected:
                    raise ArithmeticError("clean feedback changed")
    if list(map(len,menus)) != [1,1,64]:
        raise ArithmeticError("wrong class sizes")
    return dict(programs=len(menus[2]), monotone=monotone, supports=sorted(supports),
                increasing=sorted(increasing_supports), single="".join(map(str,menus[1].pop())))
