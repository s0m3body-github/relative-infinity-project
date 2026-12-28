"""Recover the hidden production rule without inheriting a single deployment sign."""
from .batch import plain, submit, tests
from .reset import B, HALF, joint, strategy, cut, claims, deployment
from .policy import mix
from ..reliance.channel import EVENT, CORRECT

MODES = ("full","hit","life","mute")
PARTS = [f"r{i}" for i in range(1,24)]+[f"h{i}" for i in range(12,24)]


def evaluate(k):
    if k=="tests":
        return tests("foundations.agency.calibration.test_reset")
    h = int(k[1:])
    flags = []
    if k[0]=="r":
        masks = {mode:[n for n in range(1,h) if claims(h,n,mode)] for mode in MODES}
        if (h<18 and masks["full"]) or (h==18 and masks["full"]!=[3,4,5,6]):
            flags.append("minimum")
        return plain(dict(h=h,flags=flags,splits=masks))
    passive = B**(h+2)
    erased = B**2*mix(deployment(h,HALF),HALF)
    no_test = mix(deployment(h+2,HALF),HALF)
    arms = {}
    for mode in MODES:
        fixed = strategy(h,mode,False)
        z = strategy(h,mode,True)
        if not (z["value"]>=fixed["value"]>=erased>=z["replay"] and passive<=erased):
            flags.append([mode,"order"])
        if (z["value"]>passive)!=claims(h+2,2,mode):
            flags.append([mode,"cut"])
        if sum(sum(w) for w in joint(mode,{}).values())!=1:
            flags.append([mode,"mass"])
        arms[mode] = dict(**z,fixed=fixed["value"],birth=z["value"]*EVENT*CORRECT,
                          gain=float(z["value"]-no_test))
    if arms["full"]["range"]!=arms["life"]["range"]:
        flags.append("classification")
    if h==18 and (arms["full"]["enabled"]!=["JJ"] or arms["life"]["enabled"]):
        flags.append("trigger")
    return plain(dict(flags=flags,h=h,no_test=no_test,erased=erased,passive=passive,
                      threshold=cut(h),arms=arms))


def review(rows):
    flags = [k for k in PARTS if rows[k]["flags"]]
    return dict(flags=flags,tests=rows["tests"]["tests"],cases=len(PARTS),
                first={mode:min((i for i in range(2,24) if rows[f"r{i}"]["splits"][mode]),
                                default=None) for mode in MODES},
                gains={i:[rows[f"h{i}"]["arms"][m]["gain"] for m in MODES]
                       for i in range(12,24)},
                example=rows["h18"]["arms"]["full"])


if __name__=="__main__":
    submit("lawonly",PARTS,["signmix.json","reset-plan.md","test_reset.py","reset.py"],
           evaluate,review)
