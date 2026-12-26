"""Score immutable hardware and independent trajectories together. No manufacturing here."""
from . import score, targets
from synthesis.consolidation.world.relational.reflector.batch import run, tests

D = targets.HERE
PARTS = ["tests","labels","tables","3-1","3-2","5-1","5-2"]
FILES = [*(D/t for t in ("extension.md","protocol.md","test_score.py","score.py","bench.py",
                         "design.json","targets.py","motion.json","targets.json","manufacture.py",
                         "pointer.py","clock.py")),
         D.parent/"propagation.json","rip_queue/recipes/pointer-score-run.json",
         "rip_queue/recipes/pointer-score-score.json","rip_queue/studies/pointer-score.json"]


def evaluate(part):
    if part=="tests":
        return tests(__package__+".test_score")
    if part=="tables":
        design = score.read("design.json")
        for m in (60,90):
            for k in targets.NEW:
                if design[f"{m}-{k}"]!=score.sample(m,k)["right"]:
                    raise ValueError("A field table changed")
        return dict(flags=[],rows=len(design))
    if part=="labels":
        return score.labels()
    return score.assess(*map(int,part.split("-")))


def review(rows):
    failures = {k:rows[k]["missed"] for k in PARTS[3:] if rows[k]["missed"]}
    return dict(flags=list(failures),missed=failures,tests=rows["tests"]["tests"],
                compact={k:{i:rows[k][i] for i in ("old","ordinary","worst","window_lower",
                                                     "worst_reset_lower","position","undone")}
                         for k in PARTS[3:]})


if __name__=="__main__":
    run("pointer-score",PARTS,FILES,evaluate,review)
