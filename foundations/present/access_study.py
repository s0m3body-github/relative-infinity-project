"""An internal calibration, a privileged reset and an experimental screen."""
import io
import json
from contextlib import redirect_stdout

from synthesis.consolidation.world.relational.reflector.batch import run, tests
from simulator.present.__main__ import main
from simulator.present.access import laboratory, screen
from .order_study import D, FILES as TRAIN
from .capacity_study import FILES as TOKEN
from .receiver_study import FILES as SENSOR

FILES = [*TRAIN, *TOKEN, *SENSOR, *(D/f for f in ("access-plan.md", "access-push.json",
         "test_access.py", "order_study.py", "capacity_study.py", "receiver_study.py",
         "order.json", "capacity.json", "receiver.json")),
         "simulator/present/access.py", "simulator/present/__main__.py",
         *(f"simulator/candidates/{f}.py" for f in
           ("__init__", "audit", "links", "search", "test_candidates")),
         f"rip_queue/studies/present-access.json", f"rip_queue/recipes/present-access-run.json",
         f"rip_queue/recipes/present-access-score.json"]
PARTS = ["tests", "reference", *("boost"+str(i) for i in range(37))]


def evaluate(part):
    if part == "tests":
        return tests(*(__package__+".test_"+key for key in
                     ("train", "order", "capacity", "field", "receiver", "access")),
                     "simulator.candidates.test_candidates")
    if part == "reference":
        with redirect_stdout(io.StringIO()) as out:
            main(["field", "--speed", "-0.6"])
        z = json.loads(out.getvalue())
        lithium = screen()
        flags = []
        if z["new"]["side"] != "left" or z["old"]["side"] != "right":
            flags.append("receiver")
        if not lithium["matched"]["passes"] or lithium["unequal"]["passes"]:
            flags.append("ion")
        return dict(probe=z, lithium=lithium, flags=flags)
    b = (int(part[5:])-18)/20
    rows = [laboratory(b, r/20) for r in range(-16, 17)]
    worst = max(r["error"] for r in rows)
    return dict(boost=b, error=worst, cases=len(rows), parked=rows[16], moving=rows[28],
                flags=[] if worst < 1e-10 else ["boost"])


def review(rows):
    runs = [r for k, r in rows.items() if k.startswith("boost")]
    return dict(tests=rows["tests"]["tests"], worst=max(r["error"] for r in runs),
                cases=sum(r["cases"] for r in runs), lithium=rows["reference"]["lithium"],
                flags=[] if len(runs) == 37 else ["missing boost"])


if __name__ == "__main__":
    run("present-access", PARTS, FILES, evaluate, review)
