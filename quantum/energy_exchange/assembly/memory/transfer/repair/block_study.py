"""Independently test the code space, unchanged gate, and local extraction."""
from pathlib import Path
from synthesis.consolidation.world.relational.reflector.batch import run, tests
from . import block as b

D = Path(__file__).parent
FILES = [*(D/f for f in ("__init__.py", "protocol.md", "plan-push.json", "block.py",
                         "test_block.py")),
         *(D.parent/f for f in ("channel.py", "passage.py", "dependence.json", "handoff.json")),
         f"rip_queue/studies/repair-block.json", f"rip_queue/recipes/repair-block-run.json",
         f"rip_queue/recipes/repair-block-score.json"]
ANGLES = (0., .0001, .001, .003, .01, .03, .05, .1, .2, .5)
PARTS = ["tests", "single", *(f"size{n}" for n in (1, 3, 5, 7)),
         "aligned", "positive", "three", "misaligned", *(f"phase{i}" for i in range(16)),
         *(f"angle{i}" for i in range(len(ANGLES)))]


def evaluate(part):
    if part == "tests":
        return tests(__package__+".test_block")
    if part.startswith("size"):
        return dict(**b.enumerate_spaces(int(part[4:])), flags=[])
    if part.startswith("phase"):
        records, defect = {}, 0.
        for z in range(int(part[5:]), 128, 16):
            r = b.transmit(0, z)
            corrected = z ^ b.FIX[b.SYN[z]]
            predicted = 1-int(corrected).bit_count() % 2
            defect = max(defect, r["drift"], r["undo"], abs(r["bell"]-predicted),
                         abs(1-r["kept"]), abs(r["record"]-int(b.SYN[z])))
            records[str(z)] = r
        return dict(records=records, error=defect, flags=["extract"] if defect > 1e-10 else [])
    if part == "single":
        data = [b.transmit(x*m, z*m, full=True) for x, z in ((1, 0), (0, 1), (1, 1))
                for m in (1, 2, 4, 8, 16, 32, 64)]
        error = max(max(r["drift"], r["undo"], abs(1-r["bell"])) for r in data)
        return dict(error=error, data=data, wrong=b.transmit(0, 1, offset=3),
                    flags=["pauli"] if error > 1e-10 else [])
    if part.startswith("angle"):
        a = ANGLES[int(part[5:])]
        c = b.coherent(a)
        return dict(angle=a, channel=c, gate=b.action("aligned", a, a),
                    flags=["rotation"] if c["error"] > 1e-10 else [])
    row = b.action(part)
    return dict(**row, flags=["gate"] if row["isometry"] > 1e-10 or (
                part == "aligned" and row["defect"] > 1e-10) else [])


def review(rows):
    records = {int(z): r for t in rows.values() for z, r in t.get("records", {}).items()}
    assert len(records) == 128
    return dict(flags=[], tests=rows["tests"]["tests"],
                error=max(r.get("error", 0.) for r in rows.values()),
                spaces=[r for k, r in rows.items() if k.startswith("size")],
                gates={k: rows[k] for k in ("aligned", "positive", "three", "misaligned")},
                bad=[sum(z.bit_count() == w and r["bell"] < .5 for z, r in records.items())
                     for w in range(8)])


if __name__ == "__main__":
    run("repair-block", PARTS, FILES, evaluate, review)
