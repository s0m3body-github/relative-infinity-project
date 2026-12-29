"""Identify the delayed component of an arbitrary aligned rule using only replies."""
from functools import lru_cache

from .delay import step
from .ports import aligned

GATES = aligned()


def estimates(gate):
    return (gate[1]&1) | ((gate[2]&1)<<1)


RIGHT = [estimates(f) for f in GATES]


def swap(gate):
    """Swap the receiver outputs for phase two, keeping the input order fixed."""
    return tuple(((v&1)<<1) | (v>>1) for v in gate)


def join(left,right):
    return (0, (left&1)*2+(right&1), (left&2)+(right>>1), 3)


def action(left,right,x):
    return join(left,right)[x] ^ x


def initial(a,b,bound):
    """All candidates after bound clean 00 inputs, earliest records low."""
    return tuple((j,d,a>>(bound-d)) for d in range(1,bound+1)
                 if b>>d == a % (1<<(bound-d)) for j in range(16))


def terminal(state):
    target = RIGHT[state[0][0]]
    return target if all(RIGHT[j]==target for j,_,_ in state) else None


def pairs(state):
    groups = [0]*4
    for j,_,_ in state:
        groups[RIGHT[j]] += 1
    return (len(state)**2-sum(n*n for n in groups))//2


def choose(state):
    def separated(x):
        counts = [[0]*4 for _ in range(2)]
        for j,_,line in state:
            expected = (GATES[j][x]^line)&1
            counts[expected][RIGHT[j]] += 1
        a,b = counts
        return sum(a)*sum(b)-sum(l*r for l,r in zip(a,b))
    return max(range(3),key=separated)


def advance(state,x):
    replies = [[] for _ in range(4)]
    for j,d,line in state:
        predicted = GATES[j][x] ^ (line&1)
        for reply in (predicted,predicted^2):
            bit = (reply^predicted)>>1
            pending = (line>>1) | (bit<<(d-1))
            replies[reply].append((j,d,pending))
    return {i:tuple(row) for i,row in enumerate(replies) if row}


def terminal_table(bound):
    n = 96*bound*bound
    length = bound
    while n:
        n = 2*n//3
        length += 1
    return length


def verify(bound,a):
    """Traverse reachable observer states and cross-check by physical steps."""
    @lru_cache(maxsize=16384)
    def visit(state):
        target = terminal(state)
        if target is not None:
            if any(estimates(GATES[j])!=target for j,_,_ in state):
                raise ArithmeticError("wrong acquisition")
            return 0,1
        x = choose(state)
        children = advance(state,x)
        # Analyst enumerates both emissions from each viable physical line.
        predicted = {}
        for j,d,line in state:
            for bit in (0,1):
                y,next_line = step(GATES[j],x,d,line,bit)
                predicted.setdefault(y,[]).append((j,d,next_line))
        if children!={k:tuple(v) for k,v in predicted.items()}:
            raise ArithmeticError("wrong physical updates")
        size = pairs(state)
        worst = leaves = 0
        for child in children.values():
            if 3*pairs(child)>2*size:
                raise ArithmeticError("insufficient progress")
            depth,count = visit(child)
            leaves += count
            worst = max(worst,depth+1)
        return worst,leaves

    worst = terminals = 0
    for b in range(1<<bound):
        root = initial(a,b,bound)
        # The warm-up comparison uses B after the unknown initial line exits.
        for d in range(1,bound+1):
            line = b % (1<<d)
            observed = 0
            for t in range(bound):
                y,line = step(GATES[0],0,d,line,(a>>t)&1)
                observed |= (y&1)<<t
            if (observed==b)!=((0,d,line) in root):
                raise ArithmeticError("wrong preload filter")
        depth,count = visit(root)
        worst = max(worst,depth+bound)
        terminals += count
    return {"max":worst,"transcripts":terminals}
