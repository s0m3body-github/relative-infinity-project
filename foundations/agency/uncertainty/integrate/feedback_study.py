"""Test one retained calibration flag before opening the long channel."""
from . import receiver_study as parent, feedback as lab
from synthesis.consolidation.world.relational.reflector.batch import run, tests
from fractions import Fraction as F
D = parent.D
NAME = "agency-policy"
FILES = [*parent.FILES,parent.__file__,D/"feedback.py",D/"test_feedback.py",D/"receiver.json",D/"training-plan.md",D/"training-plan-push.json",
         f"rip_queue/studies/{NAME}.json",
         *(f"rip_queue/recipes/{NAME}-{a}.json" for a in ("run","score"))]
PARTS = ["tests","threshold",*(f"{tag}{i}" for tag,n in (("b",16),("k",9),("s",11)) for i in range(n))]


def evaluate(part):
    if part=="tests":
        return tests(__package__+".test_feedback")
    if part=="threshold":
        lo,hi = F(0),F(1,2)
        for _ in range(60):
            mid = (lo+hi)/2
            if lab.gain(mid)>0:
                lo = mid
            else:
                hi = mid
        assert lab.gain(lo)>0>lab.gain(hi)
        return dict(flags=[],limits=[str(lo),str(hi)],point=float(lo))
    i = int(part[1:])
    if part.startswith("k"):
        return lab.policy(i)
    if part.startswith("b"):
        routes = []
        for word,a,b in list(lab.d.weights(parent.P,4))[i::16]:
            ports = lab.prepare(word)
            yes,n,trace = lab.follow(ports,1)
            assert yes==int(a>b) and n==len(lab.r.delayed(word)[1])
            no = lab.follow(ports,0)[0]
            assert lab.follow(ports,1,2)[0]==yes and not lab.follow(ports,1,3)[0]
            assert lab.follow(ports,1,1,3)[0]==no
            routes.append(["".join(map(str,word)),yes,no,n,trace])
        return dict(flags=[],routes=routes)
    t = F(i,20)
    full = use = coarse = 0
    for word,a,b in lab.weighted(t):
        ports = lab.prepare(word)
        full += max(a,b)/2
        use += (a if lab.follow(ports,1)[0] else b)/2
        coarse += (a if lab.follow(ports,0)[0] else b)/2
    assert use-coarse==lab.gain(t) and max(use,coarse)==full
    return dict(flags=[],flip=float(t),opening=float(use),best=float(full))


def review(rows):
    flags = [k for k,y in rows.items() if y["flags"]]
    signals = [v for k,y in rows.items() if k.startswith("b") for v in y["routes"]]
    assert len({x[0] for x in signals})==256
    training = [rows[f"k{i}"] for i in range(9)]
    assert training[0]["always"]==training[0]["trained"]
    assert all(x["swapped"]<x["always"]<x["trained"] for x in training[1:])
    return dict(flags=flags,tests=rows["tests"]["tests"],words=len(signals),
                change=rows["threshold"],examples=training[::4])


if __name__=="__main__":
    run(NAME,PARTS,FILES,evaluate,review)
