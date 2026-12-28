"""All reachable train cuts with signed motion, delay and scale controls."""
from synthesis.consolidation.world.relational.reflector.batch import run, tests
from simulator.present.order import contrast
from simulator.present.train import Train
from .train_study import D, FILES as TRAIN

FILES = [*TRAIN, D/"train_study.py", D/"train.json", D/"test_order.py",
         "simulator/causal.py", "simulator/present/order.py",
         f"rip_queue/studies/present-order.json", f"rip_queue/recipes/present-order-run.json",
         f"rip_queue/recipes/present-order-score.json"]
PARTS = ["tests", *("layout"+str(i) for i in range(36))]


def evaluate(part):
    if part == "tests":
        return tests(__package__+".test_train", __package__+".test_order")
    n = int(part[6:])
    u = Train((-.9, -.6, 0., .6, .9, .98)[n%6], (.5, 1., 2.)[n//12],
              hold=(.125, .125) if (n//6)%2 == 0 else (.25, 2.))
    return dict(v=u.speed, length=u.length, hold=u.hold, **contrast(u))


def review(rows):
    runs = [r for k, r in rows.items() if k != "tests"]
    return dict(tests=rows["tests"]["tests"], nominal=rows["layout15"],
                total_extensions=sum(r["extensions"] for r in runs),
                total_diamonds=sum(r["diamonds"] for r in runs),
                unconstrained=sum(r["input_extensions"] for r in runs),
                flags=[] if all(sum(r["marked"].values()) == r["extensions"] for r in runs)
                else ["count"])


if __name__ == "__main__":
    run("present-order", PARTS, FILES, evaluate, review)
