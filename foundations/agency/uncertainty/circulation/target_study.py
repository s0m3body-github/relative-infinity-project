"""Clock the feedback, separate both settings and score every answer through a collision."""
from . import policy_study as parent, target as lab
from synthesis.consolidation.world.relational.reflector.batch import run, tests
import numpy as np
import json
D = parent.D
NAME = "agency-playout"
FILES = [*parent.FILES,parent.__file__,D/"target.py",D/"test_target.py",D/"policy.json",D/"game.json",D/"target-plan.md",D/"target-plan-push.json",
         f"rip_queue/studies/{NAME}.json",
         *(f"rip_queue/recipes/{NAME}-{a}.json" for a in ("run","score"))]
PARTS = ["tests","depth",*[f"{a}{i}" for a,n in (("s",32),("m",16),("g",50)) for i in range(n)]]


def evaluate(part):
    if part=="tests":
        return tests(__package__+".test_target")
    if part=="depth":
        count = lab.distinct()
        return dict(flags=[] if count==4 else ["memory"],count=count)
    j = int(part[1:])
    if part[0]=="s":
        return lab.sweep(j)
    if part[0]=="m":
        return lab.messages(j)
    return lab.play(1+j%10,min(4,1+j//10),1. if j<40 else 1.8)


def review(rows):
    flags = [k for k,y in rows.items() if y["flags"]]
    words = sum(rows[f"m{i}"]["words"] for i in range(16))
    counts = sum(np.array(rows[f"s{i}"]["counts"]) for i in range(32))
    assert counts[0].sum()==65536 and words==262144
    before = json.loads((D/"policy.json").read_bytes())["audit"]["pilot"]
    recorded = json.loads((D/"game.json").read_bytes())["results"]
    scores = []
    error = 0.
    enabled = []
    for group in range(5):
        boots = []
        for j in range(10):
            data = rows[f"g{10*group+j}"]
            error = max(error,data["error"],np.linalg.norm(
                np.array(data["blocks"]["held"])-recorded[f"t{j+1}"]["table"]))
            # Sum the physical joint masses for a failed calibration
            # update. Each step starts in its actual conditional state.
            f = sum(v[-1] for v in data["blocks"]["weights"] if not v[0] and v[3])
            powers = np.array([f**a*(1-f)**(16-a) for a in range(17)])
            total,normal,reset,stale = counts@powers
            assert abs(total-1)<1e-10
            if group==0:
                enabled.append(float(normal))
            low,high = data["wins"]
            boot = np.array([0.,total,normal,reset,stale]) if group<2 else np.zeros(5)
            boots.append(low+(high-low)*boot)
        scores.append(np.mean(boots,axis=0).tolist())
    error = max(error,abs(before["trained"]-scores[0][2]),
                *(abs(x-y) for x,y in zip(enabled,before["enable"])))
    if error>1e-9:
        flags.append("independent score")
    return dict(flags=flags,tests=rows["tests"]["tests"],words=words,counts=counts.tolist(),
                worst=float(error),scores=scores,enable=enabled,depth=rows["depth"]["count"])


if __name__=="__main__":
    run(NAME,PARTS,FILES,evaluate,review)
