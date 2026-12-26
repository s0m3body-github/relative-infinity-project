"""Independent residue matrices and a read-only replay of the finite certificates."""
from pathlib import Path
from synthesis.consolidation.world.relational.reflector.batch import run, tests
from rip_queue.architecture_review import portable
from . import matching as m, recheck

HERE = Path(__file__).parent
BASE = "quantum.electron_current.radiation.moving.transport.stress.clock.collective"
CONTROLS = ("internal","medium","direction","doublet")
IDS = ("internal-transfer.v1","scale-medium.v1","scale-direction.v1","scale-doublet.v1")
PARTS = (["tests","verify","proofs"]+["old-"+k for k in CONTROLS]+
         [f"{k}-{n}" for k in m.KINDS for n in (1,2,3)])
FILES = [*(HERE/f for f in ("matching-protocol.md","matching.py","recheck.py","test_matching.py",
                 "test_recheck.py","measurements.json","propagation.json","transfer.json",
                 "certificate.py","counting.py","transfer.py")),
         *sorted((HERE/"input").glob("hp*")),
         *(m.PARENT/f for f in ("internal.json","medium.json","first.json","doublets.json","directions.json")),
         *(m.PARENT/("test_"+k+".py") for k in CONTROLS),
         *("simulator/lab/specs/"+k+".json" for k in IDS),
         "synthesis/consolidation/returns/pattern/compact/balls/field.json",
         "rip_queue/recipes/phase-matching-run.json","rip_queue/recipes/phase-matching-score.json",
         "rip_queue/studies/phase-matching.json"]


def evaluate(part):
    if part=="tests":
        return tests(__package__+".test_matching",__package__+".test_recheck")
    if part=="verify":
        rows = portable("verify",*IDS)
        if set(r["id"] for r in rows)!=set(IDS):
            raise ValueError("Missing experiment")
        return dict(flags=[],controls=[{k:r[k] for k in ("id","evidence_mode","flags")} for r in rows])
    if part=="proofs":
        return recheck.verify()
    kind,n = part.split("-")
    if kind=="old":
        return tests(BASE+".test_"+n)
    return m.trial(int(n),kind)


def review(rows):
    results = [r for r in rows.values() if "grids" in r]
    flags = []
    if len(results)!=6 or any(r["null_projection"]["fine"]>1e-10 for r in results):
        flags.append("projection")
    return dict(flags=flags,tests=sum(x.get("tests",0) for x in rows.values()),
                matrix_error=max(x["matrix_error"] for r in results for x in r["graphs"].values()),
                smallest_singular=min(x["singular"][-1] for r in results for x in r["grids"].values()),
                coefficient_error=max(abs(t-1) for r in results
                                      for x in r["grids"].values() for t in x["coefficients"]))


if __name__=="__main__":
    run("phase-matching",PARTS,FILES,evaluate,review)
