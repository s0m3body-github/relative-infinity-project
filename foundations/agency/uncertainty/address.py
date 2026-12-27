"""Display arbitrary histories by paying either in storage or in the rule."""
from functools import lru_cache


@lru_cache(maxsize=32)
def cycle(d):
    # Euler tour on ordered pairs. Each directed edge appends one digit.
    unused = [d]*(d*d)
    stack, path = [0], []
    while stack:
        x = stack[-1]
        if unused[x]:
            unused[x] -= 1
            stack.append((x%d)*d+unused[x])
        else:
            path.append(stack.pop()%d)
    return tuple([0]+path[::-1])


@lru_cache(maxsize=64)
def coordinates(n, mode):
    h = (n+1)//2
    if mode=="fixed":
        return h, None
    d = 1
    while d**3 < (n*h if mode=="shared" else h):
        d += 1
    if mode=="shared":
        code = cycle(d)
        ids = [code[j*n:(j+1)*n] for j in range(h)]
    elif mode=="site":
        ids = [tuple((t//d**(i%3))%d for i in range(n)) for t in range(h)]
    else:
        raise ValueError(mode)
    return 1+(d-1).bit_length(), ids


def build(n,rows,mode):
    """The bench can choose the static tables only in the two fitted versions."""
    bits,ids = coordinates(n,mode)
    if ids is None:
        return [sum(((row>>i)&1)<<t for t,row in enumerate(rows)) for i in range(n)],None
    masks = [dict() for _ in range(n if mode=="site" else 1)]
    coded = [[(tag<<1)|((row>>i)&1) for i,tag in enumerate(tags)]
             for row,tags in zip(rows,ids)]
    for t in range(1,len(rows)):
        for i in range(t,n-t):
            key = tuple(x>>1 for x in coded[t-1][i-1:i+2])
            table = masks[i%len(masks)]
            if key in table:
                raise ValueError("Repeated address")
            table[key] = coded[t][i]
    return coded[0],masks


def emit(state,tables,h):
    """No clock, target, hidden output path or query at any cell."""
    for _ in range(h):
        yield sum((v&1)<<i for i,v in enumerate(state))
        if tables is None:
            state = [v>>1 for v in state]
        else:
            digits = [0]+[v>>1 for v in state]+[0]
            state = [tables[i%len(tables)].get(tuple(digits[i:i+3]),0)
                     for i in range(len(state))]


def demonstrate(n,rows,mode):
    state,tables = build(n,rows,mode)
    bits,_ = coordinates(n,mode)
    if max(state)>=1<<bits or any(v>=1<<bits for tab in tables or [] for v in tab.values()):
        raise ValueError("Word size")
    ok = all(not (((1<<(n-2*t))-1)&((y^rows[t])>>t))
             for t,y in enumerate(emit(state,tables,len(rows))))
    return dict(bits=bits,entries=sum(map(len,tables or [])),agrees=ok)
