"""All attainable transcripts after both delay orientations, using symmetry."""
from itertools import product
from ..batch import submit,tests
from .delay import step
from .ports import ISOLATED
from .reverse import GATES,verify,terminal_table,estimates,swap,join,action

BOUNDS = range(2,7)
PARTS = [str(d)+"-"+str(i) for d in BOUNDS for i in range(1<<min(d,4))]


def evaluate(k):
    if k=="tests":
        return tests("foundations.agency.shared.lag.test_reverse")
    d,i = map(int,k.split("-"))
    rows = [verify(d,a) for a in range(i,1<<d,16)]
    return dict(flags=[],bound=d,initial=len(rows),depth=max(r["max"] for r in rows),
                histories=sum(r["transcripts"] for r in rows))


def review(rows):
    report = {}
    flags = []
    for d in BOUNDS:
        group = [rows[k] for k in PARTS if rows[k]["bound"]==d]
        depth = max(t["depth"] for t in group)
        if depth>terminal_table(d) or sum(t["initial"] for t in group)!=1<<d:
            flags.append("deadline or coverage")
        report[str(d)] = dict(worst=depth,limit=terminal_table(d),
                              transcripts=sum(t["histories"] for t in group))
    uses = missing = 0
    if {swap(g) for g in GATES}!=set(GATES):
        flags.append("orientation")
    for gate in GATES:
        right = estimates(gate)
        left = estimates(swap(gate))
        if join(left,right)!=gate:
            flags.append("join")
        for x,d,b in product(range(4),range(1,8),(0,1)):
            command = action(left,right,x)
            erased = action(left,0,x)
            for preload in range(1<<d):
                target = step(ISOLATED,x,d,preload,b)
                if step(gate,x,d,preload,b,command)!=target:
                    raise ArithmeticError("action failed")
                missing += int(step(gate,x,d,preload,b,erased)!=target)
                uses += 1
    return dict(flags=flags,tests=rows["tests"]["tests"],bounds=report,
                decisions=uses,erased_errors=missing)


if __name__=="__main__":
    submit("lagreverse",PARTS,["lag/"+s for s in ("__init__.py","protocol.md",
           "challenge.md","reversal-plan.md","ports.py","delay.py","reverse.py",
           "test_reverse.py")],evaluate,review)
