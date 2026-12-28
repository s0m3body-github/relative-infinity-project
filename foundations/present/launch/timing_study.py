"""Close the timing discrepancy, including the independent charge diagnostic."""
import json
from synthesis.consolidation.world.relational.reflector.batch import run, tests
from .bracket_study import D, FILES as BRACKET
from .split_study import PARTS as ORIGINAL
from .bracket_study import PARTS as ADAPTIVE
from .timing import flight

FILES = [*BRACKET, *(D/f for f in ("bracket_study.py", "bracket.json", "split.json",
                                   "timing-plan.md", "timing-push.json", "timing.py", "test_timing.py")),
         "rip_queue/studies/present-timing.json", "rip_queue/recipes/present-timing-run.json",
         "rip_queue/recipes/present-timing-score.json"]
PARTS = ["tests", *("scan-"+k for k in ORIGINAL[1:]), *("plus-"+k for k in ADAPTIVE[1:]),
         *("minus-"+k for k in ADAPTIVE[2:])]


def evaluate(part):
    if part == "tests":
        return tests(__package__+".test_timing")
    mode, j, n = part.split("-")
    z = flight("minus" if mode == "minus" else "plus", int(j)/(2 if mode == "scan" else 8), int(n))
    ok = all(z[t]["core"] and None not in z[t]["qx"] for t in ("early", "ticks", "late"))
    return dict(**z, flags=[] if ok else ["record"])


def review(rows):
    flags, comparison = [], []
    for mode, file in (("scan", "split"), ("plus", "bracket")):
        old = json.loads((D/(file+".json")).read_text())["results"]
        for k, original in old.items():
            if k == "tests":
                continue
            current = rows[mode+"-"+k]
            for t in ("early", "late"):
                a, b = original[t], current[t]
                if a["opposes"] != b["opposes"]:
                    flags.append(["sign", mode, k, t])
                comparison.extend(abs(a[key]-b[key]) for key in ("matter", "velocity", "error", "beam"))
                comparison.extend(abs(p-q) for p,q in zip(a["core"], b["core"], strict=True))
    if max(comparison) > 1e-10:
        flags.append("original reading")

    def both(key, when):
        return rows[key]["early"]["opposes"] and rows[key][when]["opposes"]

    scan = [j/2 for j in range(480, 497)
            if all(both(f"scan-{j}-{n}", "ticks") for n in (16, 32))]
    if not scan:
        flags.append("literal half-unit scan")
    common = {}
    for when in ("ticks", "late"):
        common[when] = [j/8 for j in (1933, 1934, 1935)
                        if all(both(f"{kind}-{j}-{n}", when) for kind in ("plus","minus")
                               for n in (16, 32, 64))]
        if not {241.625, 241.75}.issubset(common[when]):
            flags.append(["reversal", when])
    for key, row in rows.items():
        if key == "tests" or row["d"] not in (241.625, 241.75):
            continue
        sign = 1 if row["kind"] == "plus" else -1
        if not all(v is not None and sign*v < 0 for v in row["late"]["drift"][1:]):
            flags.append(["charge direction", key])
    return dict(tests=rows["tests"]["tests"], literal=scan, common=common,
                max_replay_difference=max(comparison), flags=flags)


if __name__ == "__main__":
    run("present-timing", PARTS, FILES, evaluate, review)
