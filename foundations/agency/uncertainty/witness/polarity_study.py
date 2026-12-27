"""Accessible signs on every spatial subset and an independent short flight."""
from . import readout_study as parent, polarity as p
from synthesis.consolidation.world.relational.reflector.batch import run, tests

D = parent.D
NAME = "agency-polarity"
FILES = [*parent.FILES,parent.__file__,*(D/x for x in ("polarity-plan.md",
         "polarity-plan-push.json","polarity.py","test_polarity.py","decode.json","compress.json")),
         f"rip_queue/studies/{NAME}.json",
         *(f"rip_queue/recipes/{NAME}-{a}.json" for a in ("run","score"))]
PARTS = ["tests",*(f"{tag}-{j}" for tag in p.LAWS for j in (*range(16),"prefix"))]


def evaluate(part):
    if part=="tests":
        return tests(__package__+".test_polarity")
    law,k = part.split("-")
    if k=="prefix":
        x = p.prefix(law)
        return dict(flags=[] if x["error"]<1e-10 else ["amplitudes"],**x)
    return p.identified(law,int(k))


def review(rows):
    flags = [k for k,y in rows.items() if y["flags"]]
    report = {}
    for name in p.LAWS:
        parts = [rows[f"{name}-{j}"] for j in range(16)]
        all_rows = [r["checks"] for r in parts]
        if any(all_rows[i]>all_rows[j] for i in range(16) for j in range(16) if i&j==i):
            flags.append(name)
        report[name] = dict(subsets=all_rows,**{k:v for k,v in parts[15].items()
                                                 if k not in ("pattern","witness","flags")})
    if report["fresh"]!=report["preloaded"]:
        flags.append("equal")
    return dict(flags=flags,series=report,tests=rows["tests"]["tests"],
                worst=max(y.get("error",0.) for y in rows.values()))


if __name__=="__main__":
    run(NAME,PARTS,FILES,evaluate,review)
