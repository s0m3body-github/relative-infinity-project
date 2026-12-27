"""Exhaust all first words via their shifts. Check list sizes by a second solver."""
from collections import Counter
from pathlib import Path
from . import orbitshift as o, quiz as q
from synthesis.consolidation.world.relational.reflector.batch import run, tests

D = Path(__file__).parent
NAME = "agency-orbitquiz"
FILES = [*(D/y for y in ("__init__.py","protocol.md","orbitshift.py","orbitshift.json",
                          "quiz-plan.md","quiz-plan-push.json","quiz.py","test_quiz.py")),
         f"rip_queue/studies/{NAME}.json",
         *(f"rip_queue/recipes/{NAME}-{a}.json" for a in ("run","score"))]
SPLIT = {5:1,7:1,11:1,13:2,17:10,19:32}
KINDS = ("clean","mirror","damage")
PARTS = ["tests",*(f"lists-{m}-{i}" for m,c in SPLIT.items() for i in range(c)),
         *(f"return-{m}-{k}" for m in SPLIT for k in KINDS)]


def capacity(x,m):
    # Independent conflict graph. Two multipliers have intersecting error
    # balls iff their relative wiring sends x within two of a translation of x.
    conflict = {a for a in range(1,m)
                if o.gap(x,o.route(x,o.compile_line(q.wire(m,a))),m)<=2}
    adj = {a:{b*a%m for b in conflict} for a in range(1,m)}
    best = 0

    def visit(available,k):
        nonlocal best
        if k>best:
            best = k
        while k+len(available)>best:
            i = available.pop()
            visit(available-adj[i],k+1)

    # Symmetry allows fixing any one multiplier in an optimal solution.
    visit(set(adj)-adj[1],1)
    return best


def lists(m,i):
    flags = []
    out = {k:Counter() for k in KINDS}
    count = 0
    for x in range(i,1<<m,SPLIT[m]):
        if any(o.rotate(x,m,r)<x for r in range(1,m)):
            continue
        count += 1
        size = 1 if x in (0,(1<<m)-1) else m
        moves = [o.route(x,o.compile_line(q.wire(m,a))) for a in range(1,m)]
        clean = len({min(o.rotate(z,m,r) for r in range(m)) for z in moves})
        reverse = [o.permute(z,tuple(reversed(range(m)))) for z in moves]
        mirror = len({min(o.rotate(y,m,r) for r in range(m) for y in (z,t))
                      for z,t in zip(moves,reverse)})
        for k,expected in zip(KINDS,(clean,mirror,capacity(x,m))):
            choices = q.design(x,m,k)
            if len(choices)!=expected:
                flags.append(["maximum",x,k])
            if any(o.gap(moves[a-1],moves[b-1],m)<=2*int(k=="damage")
                   for a in choices for b in choices if a<b):
                flags.append(["overlap",x,k])
            out[k][len(choices)] += size
    return dict(flags=flags,counts={k:dict(z) for k,z in out.items()},representatives=count)


def delivery(m,kind):
    flags = []
    tested = outside = isolated = leaked = 0
    # Small rings exhaust every word and setting. Larger rings use fixed
    # sparse, dense and irregular controls, with every shift and damaged site.
    sample = range(1<<m) if m<=7 else (0,1,3,7,19,43,173,(1<<m)-1)
    for x in sample:
        choices = q.design(x,m,kind)
        menu = choices[:1<<(len(choices).bit_length()-1)]
        for idx,a in enumerate(menu):
            gates = o.compile_line(q.wire(m,a))
            for shift in range(m):
                slid = o.rotate(x,m,shift)
                views = [slid]
                if kind=="mirror":
                    views.append(o.permute(slid,tuple(reversed(range(m)))))
                for z in views:
                    y = o.route(z,gates)
                    damage = [0]+([1<<k for k in range(m)] if kind=="damage" else [])
                    for err in damage:
                        tested += 1
                        if q.receive(x,y^err,m,menu,kind)!=idx:
                            flags.append([x,shift,a,err])
            # Deterministic detectors can always pass if they know this setting.
            leaked += int(q.receive(x,q.turn(x,m,a),m,menu,kind)==idx)
            w = q.turn(x,m,menu[0])
            isolated += int(q.receive(x,w,m,menu,kind)==idx)
            if len(menu)>1 and idx:
                outside += int(q.receive(x,w,m,menu,kind)!=idx)
    if isolated!=len(sample) or leaked!=outside+isolated:
        flags.append("alternative")
    return dict(flags=flags,trials=tested,wrong_word=outside,isolated=isolated,leaked=leaked)


def evaluate(part):
    if part=="tests":
        return tests(__package__+".test_quiz")
    kind,m,v = part.split("-")
    return lists(int(m),int(v)) if kind=="lists" else delivery(int(m),v)


def review(rows):
    flags = [k for k,y in rows.items() if y["flags"]]
    report = {}
    for m,c in SPLIT.items():
        report[str(m)] = {}
        for k in KINDS:
            hist,bits = Counter(),Counter()
            for i in range(c):
                for size,n in rows[f"lists-{m}-{i}"]["counts"][k].items():
                    hist[int(size)] += n
                    bits[int(size).bit_length()-1] += n
            if sum(hist.values())!=1<<m or min(hist)<1 or max(hist)>=m:
                flags.append(["coverage",m,k])
            limit = q.limit(bits,1<<m)
            if m==19 and limit is None:
                flags.append(["shortage",k])
            report[str(m)][k] = dict(sizes={str(a):v for a,v in sorted(hist.items())},
                                    widths={str(a):v for a,v in sorted(bits.items())},limit=limit)
    return dict(flags=flags,tests=rows["tests"]["tests"],rings=report,
                trials=sum(x.get("trials",0) for x in rows.values()),
                representatives=sum(x.get("representatives",0) for x in rows.values()))


if __name__=="__main__":
    run(NAME,PARTS,FILES,evaluate,review)
