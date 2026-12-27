"""An exploratory diagnosis of the worst extra cut at 0.1% in the schedule sweep."""
from synthesis.consolidation.world.relational.reflector.batch import run, tests
from .schedule_study import FILES as BASE, D
from . import witness

FILES = [*BASE, *(D/f for f in ("schedule_study.py", "schedule.json", "witness.py",
                                 "test_witness.py")),
         f"rip_queue/studies/repair-witness.json", f"rip_queue/recipes/repair-witness-run.json",
         f"rip_queue/recipes/repair-witness-score.json"]
PARTS = ["tests", *("cut"+str(i) for i in range(1, 11))]


def evaluate(part):
    if part == "tests":
        return tests(__package__+".test_witness")
    return witness.audit(int(part[3:]))


def review(rows):
    return dict(flags=[], tests=rows["tests"]["tests"],
                change=[rows["cut"+str(i)]["leading"] for i in range(1, 11)],
                error=max(e["error"] for row in rows.values()
                          for e in (row.get("hurt_case"), row.get("help_case")) if e))


if __name__ == "__main__":
    run("repair-witness", PARTS, FILES, evaluate, review)
