"""Event ordering, exact parity transfer and classical competitors."""
from collections import Counter
import json
from pathlib import Path
from synthesis.consolidation.world.relational.reflector.batch import run, tests
from . import passage as p

D = Path(__file__).parent
FILES = [*(D/f for f in ("__init__.py", "protocol.md", "plan-push.json", "passage.py",
                         "test_passage.py")), *(D.parent/f for f in (
                         "order.py", "order.json", "timing.py", "timing.json", "motion.json")),
         f"rip_queue/studies/memory-passage.json", f"rip_queue/recipes/memory-passage-run.json",
         f"rip_queue/recipes/memory-passage-score.json"]
PARTS = ["tests", "control", "algebra", "original", *(f"sky{i}" for i in range(40))]


def evaluate(part):
    if part == "tests":
        return tests(__package__+".test_passage")
    if part == "control":
        return dict(orders=[p.verify(e) for e in p.permutations(p.TRI)],
                    contrasts={m: p.stream(m) for m in ("normal", "flip", "blank", "unrelated",
                                                        "split", "silent")},
                    output=p.inspect(p.PATH), flags=[])
    if part == "original":
        from .. import order, timing
        base = json.loads((D.parent/"order.json").read_text())["results"]
        coarse = json.loads((D.parent/"timing.json").read_text())["results"]
        checks = [k for k in ("normal", "reverse", "flip", "independent")
                  if order.challenge(k) != base[k]]
        for k, sign in (("counts", 1), ("back", -1)):
            for mode in ("both", "iid"):
                if timing.count(sign, independent=mode == "iid") != coarse[k]["series"][mode]:
                    checks.append(k+mode)
        return dict(flags=checks)
    if part == "algebra":
        return dict(binary=p.small(2), ternary=p.small(3), clifford=p.symplectic(), flags=[])
    return p.sky(int(part[3:]))


def review(rows):
    c = Counter()
    witnesses = {}
    for key in PARTS[4:]:
        data = rows[key]
        c.update({k: v for k, v in data.items() if isinstance(v, int)})
        for k, v in data["witnesses"].items():
            witnesses.setdefault(k, v)
    control = rows["control"]
    flags = []
    if c["attempts"] != 120*7**4 or c["attempts"] != c["valid"]+c["triples"]:
        flags.append("missing tracks")
    if not control["contrasts"]["normal"]["old_private"]:
        flags.append("remaining record")
    return dict(flags=flags, tests=rows["tests"]["tests"], tracks=dict(c),
                witnesses=witnesses, controls=control["contrasts"], gates=rows["algebra"])


if __name__ == "__main__":
    run("memory-passage", PARTS, FILES, evaluate, review)
