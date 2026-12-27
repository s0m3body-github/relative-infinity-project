"""What the local spin can change on an independent next pulse."""
from synthesis.consolidation.world.relational.reflector.batch import run, tests
from .swap_study import D, FILES as SFILES, PARTS as SWAPS
from .sequence_study import FILES as QFILES
from .link_study import FILES as LFILES, KINDS
from . import loop as l

FILES = [*dict.fromkeys([*SFILES, *QFILES, *LFILES]),
         *(D/f for f in ("sequence_study.py", "link_study.py", "swap_study.py", "swaps.json",
                         "sequences.json", "loop.py", "test_loop.py")),
         f"rip_queue/studies/memory-loop.json", f"rip_queue/recipes/memory-loop-run.json",
         f"rip_queue/recipes/memory-loop-score.json"]
PARTS = ["tests", *SWAPS[1:], *("link-"+k for k in KINDS)]


def evaluate(part):
    if part == "tests":
        return tests(__package__+".test_loop")
    if part.startswith("link"):
        z = {str(n): l.intervene("far-55-"+part[5:], n) for n in (1, 16, 128, 512, 1024)}
        return dict(series=z, flags=[k for k, x in z.items()
                                  if x["error"] > 1e-10 or abs(x["idle"]["gap"]) > 1e-12])
    return l.report(part)


def review(rows):
    results = {}
    for key in SWAPS[1:]:
        r = rows[key]
        x = r["decoded"]["history"]
        z = x["1024"]
        results[key] = dict(accuracy=z["accuracy"], early=x["128"]["accuracy"],
                            raw=r["raw"]["history"]["1024"]["accuracy"],
                            next=z["next"], baseline=x["0"]["next"],
                            gained=z["visitor_pair"]-x["0"]["visitor_pair"],
                            spin_contrast=z["contact"]-r["decoded"]["after_flip"]["contact"])
    return dict(flags=[], tests=rows["tests"]["tests"], swaps=results,
                error=max(rows[k]["error"] for k in SWAPS[1:]),
                contact={n: {k: v[k]["gap"] for k in ("idle", "quadrature", "detuned",
                         "population", "dephased", "lost", "flipped")}
                         for n, v in rows["link-both"]["series"].items()})


if __name__ == "__main__":
    run("memory-loop", PARTS, FILES, evaluate, review)
