"""Certainty under an unknown persistent delay. Observer sees only previous frames."""
from functools import lru_cache

from .ports import ISOLATED, CROSS, SORT
from .delay import step

CLASSES = (ISOLATED,CROSS,SORT,(0,2,2,3))
STOP = 3
FAIL = -1


def initial(bound):
    # A tuple is a hypothesis, not a sensor value. The first d exiting
    # bits are wildcards. Unfilled positions in the predicted line use zero.
    return tuple((j,d,0) for d in range(1,bound+1) for j in range(4))


def branches(state,t,x):
    replies = [[] for _ in range(4)]
    for j,d,line in state:
        value = CLASSES[j][x]
        for left in (0,1):
            sent = left ^ (value>>1)
            new = (line>>1) | (sent<<(d-1))
            right = (0,1) if t<d else ((line ^ value)&1,)
            for bit in right:
                replies[2*left+bit].append((j,d,new))
    return {i:tuple(row) for i,row in enumerate(replies) if row}


def search(bound,horizon,first):
    """Exact minimax search. Stop only when all surviving laws agree."""
    root = initial(bound)

    @lru_cache(None)
    def choice(state,t):
        if all(j==state[0][0] for j,_,_ in state):
            return STOP
        if t>=horizon:
            return FAIL
        # The left bits can always be identical. Conditional on one delay,
        # only right bits after the preload can separate remaining laws.
        counts = {}
        for _,d,_ in state:
            counts[d] = counts.get(d,0)+1
        if any(n > 1<<max(0,horizon-max(d,t)) for d,n in counts.items()):
            return FAIL
        for x in ((first,) if not t else (0,1,2)):
            if all(choice(child,t+1)!=FAIL for child in branches(state,t,x).values()):
                return x
        return FAIL

    won = choice(root,0)!=FAIL
    # Compile a finite observer. Only the public reply and controller address
    # index the next address. The plant cannot pass its identity to the code.
    policy = {}
    def compile_node(state,t):
        key = (state,t)
        if key in policy:
            return policy[key]
        x = choice(state,t)
        if x==FAIL:
            raise ArithmeticError("incomplete strategy")
        if x==STOP:
            return (-1,state[0][0])
        node = (x,{y:compile_node(child,t+1) for y,child in branches(state,t,x).items()})
        policy[key] = node
        return node

    def execute(node,gate,d,line,t):
        x,children = node
        if x==-1:
            if CLASSES[children]!=gate:
                raise ArithmeticError("observer chose wrong gate")
            return 1<<(horizon-t)
        count = 0
        for emission in (0,1):
            frame,new = step(gate,x,d,line,emission)
            count += execute(children[frame],gate,d,new,t+1)
        return count

    paths = 0
    if won:
        controller = compile_node(root,0)
        paths = sum(execute(controller,g,d,line,0) for g in CLASSES
                    for d in range(1,bound+1) for line in range(1<<d))
        if paths != 4*((1<<(bound+1))-2)*(1<<horizon):
            raise ArithmeticError("missed preloads or branches")
    return dict(wins=won,replays=paths,nodes=len(policy),checked=choice.cache_info().currsize)


def ambiguous(f,g,schedule,d,e):
    """Check that two laws with distinct delays have compatible visible frames."""
    # Connect A_i to B_(i+lag) by the XOR they must satisfy.
    adj = {}
    for gate,lag in ((f,d),(g,e)):
        for t,(x,y) in enumerate(zip(schedule,schedule[lag:])):
            u,v = 2*t,2*(t+lag)+1
            parity = (gate[x]>>1) ^ (gate[y]&1)
            adj.setdefault(u,[]).append((v,parity))
            adj.setdefault(v,[]).append((u,parity))
    colors = {}
    for u in adj:
        if u in colors:
            continue
        colors[u] = 0
        stack = [u]
        while stack:
            a = stack.pop()
            for b,c in adj[a]:
                if b not in colors:
                    colors[b] = colors[a]^c
                    stack.append(b)
                elif colors[b]!=colors[a]^c:
                    return False
    return True


def same_right(f,g):
    return all((a&1)==(b&1) for a,b in zip(f,g))


def impossible(f,g,d,e,length):
    """Independent two-hypothesis game. Every action admits a common reply."""
    @lru_cache(None)
    def overlap(t,a,b):
        if t==length:
            return True
        for x in range(4):
            def next_lines():
                for left in (0,1):
                    for right in (0,1):
                        if t>=d and (f[x]^a)&1!=right:
                            continue
                        if t>=e and (g[x]^b)&1!=right:
                            continue
                        yield ((a>>1)|((left^(f[x]>>1))<<(d-1)),
                               (b>>1)|((left^(g[x]>>1))<<(e-1)))
            if not any(overlap(t+1,u,v) for u,v in next_lines()):
                return False
        return True
    return overlap(0,0,0)
