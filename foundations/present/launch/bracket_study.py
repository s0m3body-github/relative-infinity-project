"""An explicitly adaptive refinement of the distinct momentum signs."""
from synthesis.consolidation.world.relational.reflector.batch import run, tests
from .split_study import D, FILES as SPLIT
from .split import resolve

FILES = [*SPLIT, D/"split_study.py", D/"bracket-plan.md", D/"bracket-push.json",
         f"rip_queue/studies/present-bracket.json", f"rip_queue/recipes/present-bracket-run.json",
         f"rip_queue/recipes/present-bracket-score.json"]
PARTS = ["tests", "1932-64", *(f"{j}-{n}" for j in (1933, 1934, 1935) for n in (16, 32, 64))]


def evaluate(part):
    if part == "tests":
        return tests(__package__+".test_split")
    j, n = map(int, part.split("-"))
    z = resolve(j/8, n)
    return dict(**z, flags=[] if z["early"]["core"] and z["late"]["core"] else ["returns"])


def review(rows):
    common = [j/8 for j in (1933, 1934, 1935)
              if all(rows[f"{j}-{n}"][when]["opposes"]
                     for n in (16, 32, 64) for when in ("early", "late"))]
    return dict(tests=rows["tests"]["tests"], common=common,
                flags=[] if 241.625 in common else ["adaptive sign"])


if __name__ == "__main__":
    run("present-bracket", PARTS, FILES, evaluate, review)
