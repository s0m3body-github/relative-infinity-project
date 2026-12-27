"""Place a stationary reader and two receiving spins. Disturb each feeder in turn."""
from . import readout_study as parent, decode as d
from synthesis.consolidation.world.relational.reflector.batch import run, tests

D = parent.D
NAME = "agency-partners"
FILES = [*parent.FILES,parent.__file__,D/"decode.py",D/"test_decode.py",
         f"rip_queue/studies/{NAME}.json",
         *(f"rip_queue/recipes/{NAME}-{a}.json" for a in ("run","score"))]
PARTS = ["tests","clean","classical","transpose","flip","reverse","reverse-copy",
         *(mode+str(i) for mode in ("miss","mark") for i in range(len(d.TAKE)))]


def evaluate(part):
    if part=="tests":
        return tests(__package__+".test_decode")
    row = d.swaps(part)
    flags = []
    if part=="clean" and (row["joint"]!=1 or row["home"]!=.25):
        flags.append("partners")
    if part.startswith("miss") and row["joint"]==1:
        flags.append("dispensable")
    if part.startswith("reverse") and row["home"]!=(1 if part=="reverse" else .5):
        flags.append("return")
    if part=="classical" and max(row["early"],row["late"])>.5:
        flags.append("retained")
    return dict(flags=flags,**row)


def review(rows):
    return dict(flags=[k for k,y in rows.items() if y["flags"]],tests=rows["tests"]["tests"],
        delivery=d.collect(),cases={k:rows[k] for k in PARTS[1:7]},
        loss=[rows[f"miss{i}"]["joint"] for i in range(len(d.TAKE))],
        copy=[rows[f"mark{i}"]["joint"] for i in range(len(d.TAKE))])


if __name__=="__main__":
    run(NAME,PARTS,FILES,evaluate,review)
