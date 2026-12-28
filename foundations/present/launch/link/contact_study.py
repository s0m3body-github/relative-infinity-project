"""One material channel compared with a common wave on the same local trigger."""
from itertools import product
from math import isfinite
from synthesis.consolidation.world.relational.reflector.batch import run, tests
from .link_study import D, flight

FILES=[*(D/f for f in ("__init__.py","contact-plan.md","contact-push.json","link.cpp","link.json",
                        "link_study.py","test_contact.py","contact.cpp")),D.parent/"impact/assess.py",
       "rip_queue/studies/present-contact.json","rip_queue/recipes/present-contact-run.json",
       "rip_queue/recipes/present-contact-score.json"]
PARTS=["tests"]
for n in (16,32):
    PARTS += [f"{n}_1_56_{m}_{kind}" for kind,m in product(("joined","link"),range(16))]
    for m in (0,1):
        PARTS += [f"{n}_1_56_{m}_{kind}" for kind in
                  ("blind","main","rotate","quiet","mild","wide","flip")]
        PARTS += [f"{n}_1_{l}_{m}_{kind}" for l,kind in product((52,60),("joined","link"))]
        PARTS += [f"{n}_2_56_{m}_{kind}" for kind in ("joined","link")]
    PARTS.append(f"{n}_1_56_0_missing")
PARTS += [f"64_{s}_56_{m}_{kind}" for s,m,kind in product((1,2),(0,1),("joined","link"))]


def evaluate(part):
    if part=="tests":
        return tests(__package__+".test_contact")
    lines=flight("contact.cpp",part.split("_")).splitlines()
    def parse(line, name, size):
        first,*t=line.split()
        out=list(map(float,t))
        if first!=name or len(out)!=size or not all(map(isfinite,out)):
            raise ValueError("invalid contact")
        return out
    reports=[parse(line,"A",13) for line in lines[:-2]]
    if [r[0] for r in reports]!=list(range(0,145,8)):
        raise ValueError("missing accounts")
    totals=[[sum(r[1:4])+r[10],sum(r[4:7]),sum(r[7:10])] for r in reports]
    drift=[max(abs(y-x) for y in z) for x,z in zip(totals[0],zip(*totals))]
    count,failed,low,step,kick,*times=parse(lines[-1],"I",10)
    r=parse(lines[-2],"R",5)
    flags=[]
    if max(drift)>.005:
        flags.append("balance")
    if failed or count!=16:
        flags.append("crossings")
    return dict(local=r if count==16 and not failed else None, flags=flags,times=times,
                count=count,minimum=low,increment=step,kick=kick,accounts=reports,drift=drift)


def record(row):
    if row["local"] is None:
        return None
    return [round(100000*x) for x in row["local"]]


def contrast(a,b):
    if a["local"] is None or b["local"] is None:
        return None
    return max(abs(y-x) for x,y in zip(a["local"],b["local"],strict=True))


def classify(templates,observation,length):
    if observation is None or any(t is None for t in templates):
        return None
    distances=[max(abs(a-b) for a,b in zip(t[:length],observation[:length],strict=True))
               for t in templates]
    low=min(distances)
    if distances.count(low)!=1:
        return None
    return distances.index(low)


def review(rows):
    flags,changes,predictions,transfer=[],{},{},{}
    training={k:[record(rows[f"16_1_56_{j}_{k}"]) for j in range(16)] for k in ("joined","link")}
    for label,a in rows.items():
        if label=="tests" or label.endswith("missing"):
            continue
        n,s,l,m,k=label.split("_")
        if m=="0":
            key=label.replace("_0_","_1_")
            b=rows[key]
            z=contrast(a,b)
            changes[label]=z
            if z is None or (k in ("blind","main") and z!=0):
                flags.append(["null",label])
            if abs(a["accounts"][0][1]+a["accounts"][0][2]-b["accounts"][0][1]-b["accounts"][0][2])>1e-10:
                flags.append(["energy",label])
            if label in ("16_1_56_0_joined","32_1_56_0_joined") and (z is None or z<=1e-5):
                flags.append(["no distinction",label])
        if k in ("rotate","flip"):
            err=contrast(a,rows[f"{n}_1_56_{m}_joined"])
            if err is None or err>1e-9:
                flags.append(["reflection",label])
        if k in ("blind","main"):
            continue
        template=training["link" if k=="link" else "joined"]
        predictions[label]=[classify(template,record(a),size) for size in (1,5)]
        score=transfer.setdefault(f"{n}_{s}_{l}_{k}",[0,0,0])
        score[0]+=1
        for j,x in enumerate(predictions[label]):
            score[j+1]+=int(x==int(m))
    return dict(tests=rows["tests"]["tests"],contrasts=changes,predictions=predictions,
                counts=transfer, flags=flags)


if __name__=="__main__":
    run("present-contact",PARTS,FILES,evaluate,review)
