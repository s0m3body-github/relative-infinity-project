"""Exhaust all noise pairings in the moving logical basis, with no error flag."""
from fractions import Fraction as F
from itertools import combinations, product

from . import loan
from .flight import execute

EDGES = list(combinations(range(6),2))
MATCHES = [tuple(EDGES.index(pair) for pair in m) for m in loan.PAIRS]


def mix(matrix,pairs,d):
    result = [None]*6
    for i,j in pairs:
        for u,v in ((i,j),(j,i)):
            result[u] = tuple((d-1)*x+y for x,y in zip(matrix[u],matrix[v]))
    return tuple(result)


def channels(t,d):
    # All later matchings are allowed. Equivalent row permutations have the
    # same continuations. Keep one physical representative and its multiplicity.
    data = {}
    for code in loan.ENCODERS:
        start = tuple(tuple(int(i==w) for w in code) for i in range(6))
        mat = mix(start,loan.SWAP,d)
        data[tuple(sorted(mat))] = [1,code,(loan.SWAP,),mat]
    for _ in range(1,t):
        out = {}
        for count,code,path,mat in data.values():
            for pair in loan.PAIRS:
                new = mix(mat,pair,d)
                key = tuple(sorted(new))
                if key in out:
                    out[key][0] += count
                else:
                    out[key] = [count,code,path+(pair,),new]
        data = out
    return data


def apply(mat,rows,a):
    return [tuple(sum(w*rows[a,u][j] for u,w in enumerate(row)) for j in range(4))
            for row in mat]


def utility(bank):
    actions = loan.catalog(4)
    gains = []
    for i,j in EDGES:
        x = bank[i][2]+bank[j][2]
        y = bank[i][3]+bank[j][3]
        gains.append(max(x*c+y*d for c,d,_ in actions))
    return max(gains[i]+gains[j]+gains[k] for i,j,k in MATCHES)


def search(z,t,d):
    rows = loan.incoming(z)
    total = sum(sum(v[:2]) for v in rows.values())
    data = channels(t,d)
    best = -1
    for _,code,path,mat in data.values():
        banks = [apply(mat,rows,a) for a in loan.BITS]
        n = sum(map(utility,banks))
        if n>best:
            best,encoder,program,arrival = n,code,path,banks
    gate = [max((loan.read(bank,m,F(0),"none") for m in loan.PAIRS),key=lambda q:q[0])
            for bank in arrival]
    if best*32!=sum(g[0][0] for g in gate):
        raise ArithmeticError("arrival optimization")
    return dict(code=encoder,path=program,maps=[g[1] for g in gate],rules=[g[2] for g in gate],
                score=F(best,16*loan.D*total*d**t),distinct=len(data),
                count=sum(r[0] for r in data.values()))


def replay(policy,z,d,m):
    # Run every physical flip sequence through the actual fixed permutations.
    # Convert logical labels to physical (cell,latch) before each operation.
    totals = {}
    path = policy["path"]
    for flips in product(loan.BITS,repeat=len(path)):
        code = policy["code"]
        weight = (d-1)**flips.count(0)
        for matching,flip in zip(path,flips):
            order = [w for pair in matching for w in pair]
            code = tuple(order[order.index(w)^flip] for w in code)
        record = execute(dict(policy,code=code),z,F(0),F(0),m)
        for key,value in record.items():
            totals[key] = totals.get(key,F(0))+weight*value/d**len(path)
    return totals
