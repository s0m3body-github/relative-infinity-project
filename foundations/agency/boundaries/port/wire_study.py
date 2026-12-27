"""Verify response equivalence with local updates, feedback and arbitrary initial layers."""
from pathlib import Path
from . import wire as w
from synthesis.consolidation.world.relational.reflector.batch import run, tests

D = Path(__file__).parent
NAME = "agency-wire"
FILES = [*(D / p for p in ["protocol.md","test_wire.py","wire.py"]),
         f"rip_queue/studies/{NAME}.json",f"rip_queue/recipes/{NAME}-run.json",
         f"rip_queue/recipes/{NAME}-score.json"]
SIZES = [*range(4,66,2),96,128,256,512]
PARTS = ["tests",*map(str,SIZES)]


def replay(n,kind,memory,pilots):
    # Split the independent inputs across time, terminal, and both hidden layers.
    seed = w.basis(kind,n)
    world = w.World(kind,n,memory,seed)
    t = w.circuit(world,pilots)
    bad = sum(a!=(p[::-1] if kind=="through" else p) for a,p in zip(t[n:],pilots))
    return bad


def fold(seed,n):
    d = n//2
    return tuple(layer[:d-1]+layer[d:] for layer in seed)


def adaptive(world,count,ones):
    """Every trial has its own previous pooled response, and the same clock."""
    last = 0
    result = []
    for t in range(count):
        m = w.pool(world.incoming())
        drive = (m ^ (ones if t%5==1 else 0),m & last)
        world.step(drive)
        result.append((m,*drive))
        last = m
    return result


def evaluate(part):
    if part=="tests":
        return tests(__package__+".test_wire")
    n = int(part)
    count = 3*n+7
    flags = []
    seed = w.basis("through",n)
    drives = [(1<<(2*n+2*t),2<<(2*n+2*t)) for t in range(count)]
    for memory in (0,1):
        for quiet in (False,True):
            a = w.World("arms",n,memory,None if quiet else fold(seed,n))
            b = w.World("through",n,memory,None if quiet else seed)
            raw = w.trace(a,drives)
            other = w.trace(b,drives)
            if list(map(w.pool,raw))!=list(map(w.pool,other)):
                flags.append("fold")
            if quiet and next((k for k in range(count) if raw[k]!=other[k]),None)!=n:
                flags.append("arrival")
            if memory:
                for u in reversed(drives):
                    b.step(u,backwards=True)
                if b.layers()!=w.World("through",n,1,None if quiet else seed).layers():
                    flags.append("inverse")
        a,b = (w.World(k,n,memory) for k in ("arms","through"))
        for t in range(count):
            if a.incoming()!=b.incoming():
                flags.append("symmetric")
                break
            u = (a.incoming()[0]&a.incoming()[1])^int(t%3==0)
            a.step((u,u))
            b.step((u,u))
        a = w.World("arms",n,memory,fold(seed,n))
        b = w.World("through",n,memory,seed)
        ones = (1<<(2*(n-1)))-1
        if adaptive(a,count,ones)!=adaptive(b,count,ones):
            flags.append("feedback")
    active = {k:replay(n,k,1,drives) for k in ("arms","through")}
    old = {k:replay(n,k,0,drives) for k in active}
    if any(active.values()) or not all(old.values()):
        flags.append("law control")
    pilot = [(1,0)]+[w.ZERO]*(count-1)
    passive = w.trace(w.World("through",n,1),pilot)
    # Omit feedback but retain the same local readout.
    wrong = [w.plus(x, pilot[t-2] if t>=2 else w.ZERO) for t,x in enumerate(passive)]
    if not any(wrong[n+1:]):
        flags.append("omitted feedback")
    sink = w.World("sink",n,1)
    if w.trace(sink,pilot)!=w.trace(w.World("empty",n,1),pilot) or not sink.changed:
        flags.append("outbound only")
    examples = {}
    if n in (4,8,16):
        for kind in active:
            examples[kind] = dict(raw=w.trace(w.World(kind,n,1),pilot),
                                  closed=w.circuit(w.World(kind,n,1),pilot))
    return dict(n=n, slots=count, old=old, matched=active, examples=examples, flags=flags)


def review(rows):
    if {r["n"] for r in rows.values() if "n" in r}!=set(SIZES):
        raise ValueError("Incomplete lengths")
    return dict(tests=rows["tests"]["tests"], lengths=len(SIZES), maximum=max(SIZES),
                clean=sum(r["slots"]-r["n"] for r in rows.values() if "n" in r)*2,
                flags=[k for k,r in rows.items() if r["flags"]])


if __name__=="__main__":
    run(NAME, PARTS, FILES, evaluate, review)
