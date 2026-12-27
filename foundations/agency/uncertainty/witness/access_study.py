"""All ways of collecting additional logical spins after the flight."""
from . import polarity_study as parent, access as a
from synthesis.consolidation.world.relational.reflector.batch import run, tests

D = parent.D
NAME = "agency-extra"
FILES = [*parent.FILES,parent.__file__,*(D/x for x in ("access-plan.md","access-plan-push.json",
        "polarity.json","test_access.py","access.py")),
        f"rip_queue/studies/{NAME}.json",
        *(f"rip_queue/recipes/{NAME}-{b}.json" for b in ("run","score"))]
PARTS = ["tests","local",*(f"{k}-{j}" for k in range(5) for j in range(16))]


def evaluate(part):
    if part=="tests":
        return tests(__package__+".test_access")
    if part=="local":
        word,values = a.body()
        reused,fresh = a.local(True),a.local(False)
        err = max(abs(reused-1),abs(fresh),*(abs(x-1) for x in values))
        return dict(flags=[] if err<1e-10 else ["actual"],reused=reused,fresh=fresh,
                    body=values,word=word,error=err)
    return a.verify(*map(int,part.split("-")))


def review(rows):
    flags = [k for k,y in rows.items() if y["flags"]]
    report = []
    for k in range(5):
        seq = [rows[f"{k}-{j}"] for j in range(16)]
        report.append(dict(bits=seq[0]["bits"],taps=seq[0]["taps"],tail=seq[0]["tail"],
                      surviving=[y["rank"] for y in seq],removed=[y["short"] for y in seq]))
    return dict(flags=flags,series=report,tests=rows["tests"]["tests"],local=rows["local"],
                worst=max(y.get("error",0.) for y in rows.values()))


if __name__=="__main__":
    run(NAME,PARTS,FILES,evaluate,review)
