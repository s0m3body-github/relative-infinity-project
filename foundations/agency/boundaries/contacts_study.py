"""Infer partitions anonymously. The masks enter scoring only after inference."""
from collections import Counter
from itertools import product, permutations
from pathlib import Path
from . import contacts as c
from synthesis.consolidation.world.relational.reflector.batch import run, tests

D = Path(__file__).parent
NAME = "agency-contacts"
FILES = [*(D / p for p in ["protocol.md","contacts.py","test_contacts.py"]),
         f"rip_queue/studies/{NAME}.json", f"rip_queue/recipes/{NAME}-run.json",
         f"rip_queue/recipes/{NAME}-score.json"]
PARTS = ["tests","controls"]+[f"{d}-{i}" for d,i in product(range(1,5),range(8))]
PERM = tuple(permutations(range(4)))


def ordered_trip(right,left,d):
    # A two-crossing route can wait only by bouncing on the adjacent pair.
    for out,back in ((right,left),(left,right)):
        for t in range(6):
            if out>>t&1 and any(back>>u&1 for u in range(t+d,6,2)):
                return True
    return False


def compare(d, chunk):
    hist = Counter()
    failures = []
    contexts = 0
    for right,left in product(range(chunk*8,chunk*8+8),range(64)):
        flags = set()
        z = c.run(right,left,d)
        v = c.run(right,left,d,driven=True)
        for drive,trace in ((False,z),(True,v)):
            if c.run(right,left,d,kind="chain",driven=drive, pause=2)!=trace:
                flags.add("fresh or paused")
        if c.run(right,left,d,bridge="twice")!=c.run(0,0,d):
            flags.add("irrelevant traffic")
        # Freeze the distinct effects of perturbing an old and a current bit.
        flip = c.run(right,left,d,flip=(2,0,"first"))
        if flip[2][0]^z[2][0]!=c.ONES or (
            flip!=c.run(right,left,d,kind="chain",flip=(2,0,"logical"))
            or z!=c.run(right,left,d,kind="chain",flip=(2,0,"first"))):
            flags.add("reuse")
        perm = PERM[(right*64+left)%24]
        first = None
        seen = [False,False]
        for t,(base,driven) in enumerate(zip(z,v,strict=True)):
            possible = c.infer(base)
            if possible!=c.direct(base) or possible!=c.direct(driven):
                flags.add("held-out words")
            hidden = c.relabel(driven,perm)
            if c.infer(hidden)!=c.direct(hidden) or len(possible)!=len(c.direct(hidden)):
                flags.add("renaming")
            contexts += 16
            active = c.supports(base)
            seen[0] |= bool((active[2]|active[3])&3)
            seen[1] |= bool((active[0]|active[1])&12)
            if any(seen) and first is None:
                first = t
        mask = right|left
        if first!=(d+(mask&-mask).bit_length()-1 if mask else None):
            flags.add("first arrival")
        full = c.history(z)
        if len(full)!=(1 if mask else 2) or seen!=[bool(right),bool(left)]:
            flags.add("transcript")
        hist[f"ties-{len(c.infer(z[-1]))}"] += 1
        hist["all-through-time"] += len(full)==1
        hist["both-ways"] += all(seen)
        hist["journey"] += ordered_trip(right,left,d)
        hist["both-no-journey"] += all(seen) and not ordered_trip(right,left,d)
        if flags:
            failures.append([right,left,sorted(flags)])
    return dict(calendars=512, intervals=contexts, counts=dict(hist),
                flags=failures[:4], problems=len(failures))


def controls():
    flags = []
    samples = {}
    for case in [(0,0,1),(63,63,1),(1,1,1),(1,0,4),(1,1,4),(63,63,4)]:
        trace = c.run(*case)
        samples[str(case)] = [dict(rows=c.supports(row),
                                   valid=sorted(c.direct(row))) for row in trace]
    full = c.run(63,63,1)
    if full[3]!=c.INPUT[::-1] or full[6]!=c.INPUT:
        flags.append("reversal")
    first = c.run(63,63,1,flip=(5,1,"logical"))
    if first[6][2]==full[6][2]:
        flags.append("late flip")
    events = []
    dummy = c.run(63,63,1,bridge="twice",traffic=events)
    if dummy!=c.run(0,0,1) or len(events)!=12 or not any(e[3] for e in events):
        flags.append("no traffic")
    p = c.INPUT[:2]+c.INPUT[:2][::-1]
    copies = {}
    for t in range(6):
        a,b = [c.run(63,63,1,initial=p,bridge=bridge,flip=(t,1,"logical"))
               for bridge in ("live","self")]
        copies[t] = next((k for k,(x,y) in enumerate(zip(a,b)) if x!=y),None)
    if (c.run(63,63,1,initial=p)!=c.run(63,63,1,initial=p,bridge="self")
            or any(t+1!=k for t,k in copies.items())):
        flags.append("copies")
    # Include the 15 partitions and actual visible differences in the evidence.
    nonlinear = list(c.INPUT)
    nonlinear[0] ^= nonlinear[1] & nonlinear[2]
    control = [len(c.infer(nonlinear)),len(c.direct(tuple(nonlinear)))]
    if control!=[15,2]:
        flags.append("nonlinear control")
    return dict(samples=samples, copies=copies, nonlinear=control, dummy=events,
                late=[x^y for x,y in zip(first[6],full[6])], flags=flags)


def evaluate(part):
    if part=="tests":
        return tests(__package__+".test_contacts")
    if part=="controls":
        return controls()
    return compare(*map(int,part.split("-")))


def review(rows):
    if set(rows)!=set(PARTS):
        raise ValueError("Incomplete intervention study")
    by_delay = {}
    for d in range(1,5):
        h = Counter()
        for i in range(8):
            h.update(rows[f"{d}-{i}"]["counts"])
        by_delay[d] = dict(h)
    return dict(tests=rows["tests"]["tests"], by_delay=by_delay,
                calendars=sum(r.get("calendars",0) for r in rows.values()),
                word_times=sum(r.get("intervals",0) for r in rows.values()),
                flags=[k for k,r in rows.items() if r["flags"]])


if __name__=="__main__":
    run(NAME, PARTS, FILES, evaluate, review)
