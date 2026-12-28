"""The fixed-split comparisons, global allocation and an explicit charged sender."""
from fractions import Fraction as F
import json
from pathlib import Path

from . import bodies as lab
from .batch import BODY, plain, submit, tests

PARTS = ["link"]+[f"e{i}" for i in range(64)]+[f"b{i}" for i in range(2,17)]


def fee_trial():
    rows,flags = {},[]
    for fee in lab.TIMES:
        curve = lab.scan(8,8,fee=fee)["send"]
        run = [lab.pair(fee,k,F(2,3)) for k in (0,1)]
        early = fee in ("early","before_cap")
        expected = F(4495,6144) if early else F(5487,8192)
        if run[0]!=run[1] or run[0]["score"]!=expected:
            flags.append(["execution",fee])
        if lab.value(curve,F(2,3))*lab.scan(8,8)["life"]!=expected:
            flags.append(["optimizer",fee])
        rows[fee] = dict(curve=curve, **run[0])
    own = lab.scan(8,8)["own"]
    vent = max(own, lab.scan(7,8)["own"])
    if not vent>rows["early"]["score"]>own>rows["locked"]["score"]:
        flags.append("timing")
    return plain(dict(flags=flags, timings=rows, own=own, dispose=vent))


def evaluate(part):
    if part=="tests":
        return tests(__package__+".test_bodies", "foundations.agency.surprise.test_carry")
    if part=="link":
        return fee_trial()
    n = int(part[1:])
    flags = []
    if part[0]=="b":
        row = lab.allocate(n)
        if row["tie"]!={14:F(1286,1519),15:F(1286,1519),16:F(4793,6076)}.get(n):
            flags.append("cut")
        return plain(dict(flags=flags,total=n,**row))
    e,m = n//8+1,n%8+1
    ref = Path(__file__).parent.parent/"surprise"/"carry.json"
    old = json.loads(ref.read_text())["results"][f"a{n}"]["trials"]
    for r in (0,8,14,16):
        z = lab.scan(e,m,r)
        expected = old[str(r)]
        for field in ("own","life_score","wait","life","send"):
            key = {"life":"max_life","send":"lines"}.get(field,field)
            if plain(z[field])!=expected[key]:
                flags.append([field,r])
    baseline = lab.scan(e,m)
    pulse = lab.scan(e,m,sensor="pulse")
    drain = lab.scan(e,m,sensor="drain")
    blind = lab.scan(e,m,sensor="drain",error=F(1,2))
    if blind!=baseline or min(pulse["own"],drain["own"])<baseline["own"]:
        flags.append("sensor")
    if (e,m)==(8,8) and pulse["own"]!=drain["own"]:
        flags.append("local")
    return plain(dict(flags=flags,e=e,m=m,baseline=baseline,pulse=pulse,drain=drain))


def review(rows):
    return dict(flags=[k for k in PARTS if rows[k]["flags"]], tests=rows["tests"]["tests"],
                link=rows["link"], splits={k:rows[k]["tie"] for k in PARTS if k.startswith("b")},
                improvements={s:sum(F(rows[k][s]["own"])>F(rows[k]["baseline"]["own"])
                                    for k in PARTS if k.startswith("e")) for s in ("pulse","drain")})


if __name__=="__main__":
    submit("toll",PARTS,[*BODY,"test_bodies.py","../surprise/test_carry.py",
           "../surprise/carry.json"],evaluate,review)
