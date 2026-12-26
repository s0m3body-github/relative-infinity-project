"""Check the stiffness design at each pitch, keeping adverse spring choices."""
from pathlib import Path
from synthesis.consolidation.world.relational.reflector.batch import run, tests
from ..cavity.recoil_study import FILES as EARLIER
from . import chain as m

HERE = Path(__file__).parent
FILES = [*EARLIER, *(HERE/f for f in ("protocol.md", "forecast-push.json", "chain.py", "test_chain.py",
         "../cavity/recoil_study.py", "../cavity/motion.json", "../cavity/redistribution.json"))]
PARTS = ["tests", "control"]+[f"{kind}-{tag}-{held}-{n}" for kind in ("local", "internal")
         for tag in m.c.VARIANTS for held in (0, 1) for n in m.PITCH]


def evaluate(part):
    if part in ("control", "tests"):
        name = __package__+".test_chain" if part == "tests" else __package__.rsplit(".", 1)[0]+".cavity.test_recoil"
        return tests(name)
    kind, variant, held, n = part.split("-")
    return m.trial(kind, variant, int(held), int(n))


def review(rows):
    report = {}
    for n in m.PITCH:
        cases = [rows[k] for k in PARTS if k.endswith("-"+str(n))]
        leaks = {mode: sorted(r["results"][mode]["leak"] for r in cases) for mode in m.MODES}
        report[n] = dict(leak=leaks, floor=min(r["floor"] for r in cases), omega=cases[0]["omega"],
                         difference=abs(cases[0]["reference"]-cases[0]["omega"]),
                         temporal=cases[0]["temporal"], residual=max(r["residual"]["profile"] for r in cases),
                         defect=max(v["defect"] for r in cases for v in r["results"].values()),
                         spread=max(max(r["springs"])-min(r["springs"]) for r in cases))
    return dict(pitch=report, flags=[] if report[32]["difference"] < report[8]["difference"]/8 else ["pitch"])


if __name__ == "__main__":
    run("scale-chain", PARTS, FILES, evaluate, review)
