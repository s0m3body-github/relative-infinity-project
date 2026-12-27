"""Exchange momentum coherently and recompute the identities at later collisions."""
from . import exact_study as parent, motion as lab
from synthesis.consolidation.world.relational.reflector.batch import run, tests

D = parent.D
NAME = "agency-kinetic"
FILES = [*parent.FILES,parent.__file__,D/"motion.py",D/"test_motion.py",D/"motion-plan.md",D/"motion-plan-push.json",D/"exact.json",
         f"rip_queue/studies/{NAME}.json",
         *(f"rip_queue/recipes/{NAME}-{a}.json" for a in ("run","score"))]
PARTS = ["tests",*(f"{tag}{i}" for tag,n in (("path",64),("wave",32),("blind",4)) for i in range(n))]


def evaluate(part):
    if part=="tests":
        return tests(__package__+".test_motion")
    if part.startswith("path"):
        k = int(part[4:])
        key,slot = (43,18)[k//32],str(k%32)
        x,v = lab.start(key,slot)
        bare = lab.ends(x,v,False,False)
        full = lab.ends(x,v,True,False,True)
        common = lab.ends(x,v,True,True,True)
        err = max(abs(1-bare["fidelity"]),full["negative"],
                  *(a["error"] for a in (bare,full,common)))
        assert full["routes"][0]==0 and 0 not in full["routes"][1:]
        assert full["routes"][1]!=full["routes"][2]
        return dict(flags=[] if err<1e-10 else ["path"],key=key,slot=slot,error=err,
                    steps=len(lab.crossings(x,v)),bare=bare,full=full,common=common)
    common = part.startswith("blind")
    j,i = (int(part[5:]),5) if common else divmod(int(part[4:]),len(lab.ANGLES))
    key,slot = (43,18)[j//2],str(j%2)
    x,v = lab.start(key,slot)
    t = lab.ANGLES[i]
    row = lab.amplitudes(x,v,t,common)
    err = max(row["error"],lab.scatter_check(t))
    if i in (0,7):
        direct = lab.ends(x,v,bool(i),common)
        err = max(err,*(abs(row[a]-direct[a]) for a in ("fidelity","negative","record","detector")))
    return dict(flags=[] if err<1e-9 else ["wave"],key=key,slot=slot,t=t,diagnostic=err,**row)


def review(rows):
    flags = [k for k,x in rows.items() if x["flags"]]
    report = []
    for j in range(2):
        paths = [rows[f"path{k+32*j}"] for k in range(32)]
        report.append(dict(events=paths[0]["steps"],
            coincident=sum(len(set(x["full"]["routes"]))<4 for x in paths),
            returning=sum(abs(1-x["full"]["fidelity"])<1e-9 for x in paths),
            common=sum(x["common"]["negative"]>1e-9 for x in paths),
            range=[op(x["full"]["fidelity"] for x in paths) for op in (min,max)]))
    samples = [[rows[f"wave{i+8*j}"][k] for k in ("key","slot","t","fidelity","negative","record")]
               for j in range(4) for i in range(8)]
    return dict(flags=flags,tests=rows["tests"]["tests"],paths=report,examples=samples,
                worst=max(y.get("diagnostic",y.get("error",0.)) for y in rows.values()))

if __name__=="__main__":
    run(NAME,PARTS,FILES,evaluate,review)
