"""Read a coherent circulating mask with the order of its two encounters reversed."""
from . import prior_study as parent, flight as lab
from synthesis.consolidation.world.relational.reflector.batch import run, tests

D = parent.D
NAME = "agency-maskreturn"
FILES = [*parent.FILES,parent.__file__,D/"flight.py",D/"test_flight.py",
         f"rip_queue/studies/{NAME}.json",
         *(f"rip_queue/recipes/{NAME}-{a}.json" for a in ("run","score"))]
MODES = [("turn",a,b) for a,b in [(1,1),(0,0),(1,0),(0,1),(.4,.4),(.5,.5),(.75,.75),
                                 (.625,.25),(-.5,.75),(-1,-1)]]
MODES += [("fresh",1,1),("frozen",1,1)]
PARTS = ["tests",*(f"c{i}" for i in range(4*len(MODES)))]


def evaluate(part):
    if part=="tests":
        return tests(__package__+".test_flight")
    j,i = divmod(int(part[1:]),len(MODES))
    mode,x,y = MODES[i]
    row = lab.compare(j+1,x,y,mode)
    for prep in ("pure","mixed"):
        first = lab.mark(prep,x,["hit"])
        undo = lab.mark(prep,x,["hit","hit"])
        lost = lab.mark(prep,x,["hit","copy","hit"])
        row[prep] = [first,undo,lost]
        if max(abs(x-first),abs(undo-1),abs(lost))>1e-12:
            row["flags"].append("mark")
    return row


def review(rows):
    ideal = [rows[f"c{12*i}"] for i in range(4)]
    return dict(flags=[k for k,y in rows.items() if y["flags"]],tests=rows["tests"]["tests"],
                worst=max(y.get("error",0) for y in rows.values()),
                scores=[[y[k] for k in ("n","ordinary","best","order")] for y in ideal])


if __name__=="__main__":
    run(NAME,PARTS,FILES,evaluate,review)
