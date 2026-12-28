"""Cross the near-zero regime with independent spatial and temporal updates."""
from synthesis.consolidation.world.relational.reflector.batch import run, tests
from .assess import HERE as D, bounds
from .refine import compute

FILES = [*(D/f for f in ("__init__.py","protocol.md","push.json","follow.md","follow-push.json",
                         "assess.py","test_refine.py","refine.cpp","refine.py")),
         D.parent/"radar.py",D.parent/"shape.py","simulator/present/field.py",
         f"rip_queue/studies/present-refine.json", f"rip_queue/recipes/present-refine-run.json",
         f"rip_queue/recipes/present-refine-score.json"]
PARTS = ["tests", *(f"train_{n}_{d}_1_0" for n in (16,32,48) for d in (56,448)),
         "train_16_112_1_0","train_16_224_1_0",
         *(f"pair_{n}_{j}_{s}_0" for n in (16,32,48) for j in (3866,3868,3869,3870)
           for s in (1,-1)), "pair_32_3869_1_160", "train_16_56_1_160"]


def evaluate(part):
    if part=="tests":
        return tests(__package__+".test_refine")
    mode,*args=part.split("_")
    n,j,sign,extra=map(int,args)
    d=j/16 if mode=="pair" else j
    z=compute(n,d,mode,sign,extra)
    flags=[]
    if mode=="pair":
        if not all(z["fits"]):
            flags.append("missing contour")
        else:
            z["values"]=[z["fits"][0]["v"]*1e6, z["fits"][2]["v"]*1e6,
                         z["momenta"]["12"][2]*1e6]
            if j==3869 and not bounds(z["values"],sign):
                flags.append("forecast")
    return dict(**z,flags=flags)


def review(rows):
    flags=[]
    for n in (16,32,48):
        for j in (3866,3868,3869,3870):
            a,b=(rows[f"pair_{n}_{j}_{s}_0"] for s in (1,-1))
            if "values" not in a or "values" not in b:
                flags.append(["returns",n,j])
            elif max(abs(x+y) for x,y in zip(a["values"],b["values"]))>1e-3:
                flags.append(["reflection",n,j])
    a,b=(rows[f"pair_32_3869_1_{k}"]["values"] for k in (0,160))
    box=max(abs(x-y) for x,y in zip(a,b))
    train=max(abs(rows["train_16_56_1_160"][k]-rows["train_16_56_1_0"][k])
              for k in ("v","rms","gap","offset"))
    if box>1e-3 or train>1e-8:
        flags.append("outer boundary")
    return dict(tests=rows["tests"]["tests"], box=box, train_box=train,
                held={k:r["values"] for k,r in rows.items() if "3869" in k and "values" in r},
                flash={k:[r["v"],r["gap"],r["offset"],r["rms"]] for k,r in rows.items()
                       if "train" in k},flags=flags)


if __name__=="__main__":
    run("present-refine",PARTS,FILES,evaluate,review)
