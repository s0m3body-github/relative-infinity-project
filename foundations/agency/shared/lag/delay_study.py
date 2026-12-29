"""Test every physical preload, source stream, gate and held-back correction."""
from itertools import product
from ..batch import submit,tests
from .delay import fixed,run,read,codes,recover,step,correction,no_command
from .ports import ISOLATED,aligned

PARTS = [str(d)+"-"+str(i) for d in range(1,7) for i in range(8)]


def evaluate(k):
    if k=="tests":
        return tests("foundations.agency.shared.lag.test_delay")
    d,i = map(int,k.split("-"))
    schedule = fixed(d)
    book = codes(schedule,d)
    decoder = {y:recover(book,y) for y in range(16)}
    paths = 0
    for gate in aligned()[2*i:2*i+2]:
        for word in range(1<<(len(schedule)+d)):
            frames,line = run(gate,schedule,d,word)
            learned = decoder[read(frames,d)]
            if learned!=gate:
                raise ArithmeticError("incorrect learned table")
            for x in range(4):
                command = correction(learned,x)
                for b in (0,1):
                    if step(gate,x,d,line,b,command)!=step(ISOLATED,x,d,line,b):
                        raise ArithmeticError("late action")
            paths += 1
    # All earlier fixed schedules, modulo known 11 bits (equivalent to 00).
    max_classes = max(len(set(codes(word,d))) for j,word in
                      enumerate(product(range(3),repeat=d+3)) if j%8==i)
    return dict(flags=[],paths=paths,d=d,earlier=max_classes)


def review(rows):
    report = {}
    flags = []
    for d in range(1,7):
        group = [rows[k] for k in PARTS if rows[k]["d"]==d]
        paths = sum(r["paths"] for r in group)
        earlier = max(r["earlier"] for r in group)
        if earlier!=8 or paths!=16 << (2*d+4):
            flags.append("paths or classifications "+str(d))
        report[str(d)] = dict(schedule=list(fixed(d)),earlier=earlier,paths=paths)
    histories = [no_command(f,8) for f in aligned()]
    total = sum(v["paths"] for v in report.values())
    return dict(flags=flags,tests=rows["tests"]["tests"],report=report,paths=total,
                decisions=8*total,passive_overlap=[[len(a&b) for b in histories]
                                                  for a in histories])


if __name__=="__main__":
    submit("lagtime",PARTS,["lag/"+s for s in ("__init__.py","protocol.md",
           "ports.py","delay.py","test_delay.py")],evaluate,review)
