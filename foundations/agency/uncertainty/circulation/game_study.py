"""Read the released spins after two returns including every frame and every setting."""
from . import local_study as parent, game as lab
from synthesis.consolidation.world.relational.reflector.batch import run, tests

D = parent.D
NAME = "agency-released"
FILES = [*parent.FILES,parent.__file__,D/"game.py",D/"test_game.py",D/"local.json",D/"play-plan.md",D/"play-plan-push.json",
         f"rip_queue/studies/{NAME}.json",
         *(f"rip_queue/recipes/{NAME}-{a}.json" for a in ("run","score"))]
PARTS = ["tests","classical",*(f"t{i}" for i in range(15*len(lab.MODES)))]


def evaluate(part):
    if part=="tests":
        return tests(__package__+".test_game")
    if part=="classical":
        return lab.classical()
    k,i = divmod(int(part[1:]),15)
    return lab.trial(i,lab.MODES[k])


def review(rows):
    flags = [k for k,y in rows.items() if y["flags"]]
    cells = [rows[f"t{i}"] for i in range(15)]
    scores = [[a["depth"],a["win"],a["pt"],a.get("games")] for a in cells]
    control = {k:rows[f"t{15*i+4}"]["win"] for i,k in enumerate(lab.MODES)}
    return dict(flags=flags,tests=rows["tests"]["tests"],classical=rows["classical"],
                controls=control,scores=scores,worst=max(y.get("error",0) for y in rows.values()))


if __name__=="__main__":
    run(NAME,PARTS,FILES,evaluate,review)
