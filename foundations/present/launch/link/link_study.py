"""Paired physical fields. Keep inspection accounts separate from the record."""
from itertools import combinations
from math import isfinite
from pathlib import Path
from ..impact.assess import binary
from synthesis.consolidation.world.relational.reflector.batch import run, tests

D = Path(__file__).parent
FILES = [*(D/f for f in ("__init__.py", "protocol.md", "push.json", "test_link.py", "link.cpp")),
         D.parent/"impact/assess.py", "rip_queue/studies/present-link.json",
         "rip_queue/recipes/present-link-run.json", "rip_queue/recipes/present-link-score.json"]
GRIDS = (8,16,32)
PARTS = ["tests"]
for n in GRIDS:
    PARTS += [f"{n}_1_56_90_{m}_live" for m in range(17)]
    for m in (0,1):
        PARTS += [f"{n}_1_56_96_{m}_live", f"{n}_2_56_90_{m}_live"]
        PARTS += [f"{n}_1_{l}_90_{m}_live" for l in (52,60)]
        PARTS += [f"{n}_1_56_90_{m}_{c}" for c in ("rotate","omit","weak","blind")]
    PARTS.append(f"{n}_1_56_90_0_absent")
PARTS += [f"64_{s}_56_90_{m}_live" for s in (1,2) for m in (0,1)]


def turn(freq, m):
    if freq not in (90,96):
        raise ValueError("frequency")
    return m%16 if freq==90 else 0


def flight(source, args):
    return binary("../link/"+source, args)


def evaluate(part):
    if part=="tests":
        return tests(__package__+".test_link")
    *raw, kind = part.split("_")
    n,s,l,w,m = map(int,raw)
    output=flight("link.cpp",[n,s,l,w,turn(w,m),kind])
    data={"A":[], "R":[]}
    for line in output.splitlines():
        key,*cols=line.split()
        row=list(map(float,cols))
        if not all(map(isfinite,row)) or len(row)!={"A":13,"R":6}[key]:
            raise ValueError("damaged report")
        data[key].append(row)
    if [r[0] for r in data["A"]]!=list(range(0,145,8)) or [r[0] for r in data["R"]]!=list(range(145)):
        raise ValueError("sampling")
    receive=[z[1:] for z in data["R"]]
    totals=[[sum(r[1:4])+r[10],sum(r[4:7]),sum(r[7:10])] for r in data["A"]]
    drift=[max(abs(y-x) for y in z) for x,z in zip(totals[0],zip(*totals))]
    last=data["A"][-1]
    final=dict(wave_energy=last[3],wave_charge=last[6],recoil=last[8],motion=last[12],
               changes=[y-x for x,y in zip(totals[0],totals[-1])],
               charge_matter=sum(last[4:6])-sum(data["A"][0][4:6]))
    flags=[]
    if n in (16,32) and kind!="omit" and max(drift)>=.005:
        flags.append("balance")
    return dict(cone=(l-20)/s,receive=receive,accounts=data["A"],drift=drift,final=final,flags=flags)


def distinguish(reports, width):
    pairs=[(max(abs(x-y) for x,y in zip(a[:width],b[:width])),i,j)
           for (i,a),(j,b) in combinations(enumerate(reports),2)]
    return dict(closest=min(pairs),collisions=[[i,j] for d,i,j in pairs if d<=1e-6])


def compare(a,b):
    # Positive means preparation 1 minus preparation 0.
    z=[[y-x for x,y in zip(r,s)] for r,s in zip(a["receive"],b["receive"],strict=True)]
    def peak(lo,hi):
        i=max(range(lo,hi+1),key=lambda j:abs(z[j][0]))
        return [i,z[i][0]]
    return dict(early=max(abs(x) for r in z[:int(a["cone"])] for x in r[:3]),
                middle=peak(80,112),late=peak(120,144),at96=z[96],
                all=max(abs(x) for r in z for x in r))


def review(rows):
    flags,groups,separations=[],{},{}
    for key,a in rows.items():
        if "_0_" not in key or "absent" in key:
            continue
        b=rows[key.replace("_0_","_1_")]
        z=compare(a,b)
        groups[key]=z
        if z["early"] or (("blind" in key or "_96_" in key) and z["all"]):
            flags.append(["unexpected signal",key])
        if key in ("16_1_56_90_0_live","32_1_56_90_0_live") and abs(z["middle"][1])<=1e-6:
            flags.append(["no matter witness",key])
    for n in GRIDS:
        ring=[rows[f"{n}_1_56_90_{m}_live"] for m in range(17)]
        readings=[r["receive"][96] for r in ring[:-1]]
        separations[str(n)]={name:distinguish(readings,k) for k,name in
                             ((1,"matter"),(3,"local"),(5,"aperture"))}
        if compare(ring[0],ring[-1])["all"]:
            flags.append(["extra label",n])
        for m in (0,1):
            if compare(ring[m],rows[f"{n}_1_56_90_{m}_rotate"])["all"]>1e-9:
                flags.append(["rotation",n,m])
    # At both maximizing times check the signed comparison across resolutions.
    signs={}
    for n in (16,32):
        t=groups[f"{n}_1_56_90_0_live"]["middle"][0]
        signs[str(n)]=[rows[f"{q}_1_56_90_1_live"]["receive"][t][0]-
                       rows[f"{q}_1_56_90_0_live"]["receive"][t][0] for q in (16,32)]
        if signs[str(n)][0]*signs[str(n)][1]<=0:
            flags.append(["sign",n])
    return dict(tests=rows["tests"]["tests"],groups=groups,separation=separations,
                signs=signs,flags=flags)


if __name__=="__main__":
    run("present-link",PARTS,FILES,evaluate,review)
