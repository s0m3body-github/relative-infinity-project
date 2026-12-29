"""All ternary schedules through eleven rounds and fixed longer designs."""
from itertools import product
from ..batch import submit,tests
from .faults import lengths,plan,replay

PARTS = [str(i) for i in range(32)]


def evaluate(k):
    if k=="tests":
        return tests("foundations.agency.shared.lag.test_faults")
    j = int(k)
    caps = {}
    for n in range(5,12):
        found = [0,0]
        examples = [None,None]
        for i,word in enumerate(product(range(3),repeat=n)):
            if i%32!=j:
                continue
            for kind,length in enumerate(lengths(word)):
                if length>=3:
                    found[kind] += 1
                    if examples[kind] is None:
                        examples[kind] = list(word)
        caps[str(n)] = dict(found=found,examples=examples)
    profile = []
    for e in range(j,64,32):
        word = plan(e)
        x,y = lengths(word)
        if x!=2*e+1 or len(word)!=(5*e+4 if e else 5):
            raise ArithmeticError("distance")
        profile.append([e,x,y])
    paths = replay(plan(1),j,False) if j<16 else 0
    return dict(flags=[],caps=caps,profile=profile,paths=paths)


def review(rows):
    flags = []
    summary = {}
    for n in range(5,12):
        trials = [rows[k]["caps"][str(n)] for k in PARTS]
        counts = [sum(x["found"][j] for x in trials) for j in (0,1)]
        examples = [min((x["examples"][j] for x in trials if x["found"][j]),default=None)
                    for j in (0,1)]
        summary[str(n)] = dict(counts=counts,examples=examples)
        if bool(counts[0])!=(n>=9):
            flags.append("bit-error threshold")
    return dict(flags=flags,tests=rows["tests"]["tests"],series=summary,
                shortest=[next((int(n) for n,v in summary.items() if v["counts"][i]),None)
                          for i in (0,1)],plans=64,one_bit_paths=sum(rows[k]["paths"] for k in PARTS))


if __name__=="__main__":
    submit("lagfault",PARTS,["lag/"+s for s in ("__init__.py","protocol.md",
           "ports.py","delay.py","faults.py","test_faults.py")],evaluate,review)
