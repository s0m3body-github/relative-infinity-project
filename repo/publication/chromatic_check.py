"""Extra score of the recorded values. No alteration to the frozen field scores."""
import json
from itertools import product
from pathlib import Path
import sys
from rip_queue.data import sha
from rip_queue.parallel_reductions import parents
from rip_queue.science import evidence, verdict

BASE = Path("repo/publication/drafts/hidden-phase-review")
sys.path.insert(0, str(BASE.resolve()))
from chromatic import check, controls, score

FIELD = "102260de8f0c39a2d1a815fe9a2c3284fbfed104"
LEVEL = ("coarse", "medium", "fine")
GRID = ((4,8), (6,12), (8,16))
TIMES = (400, 800, 1600, 3200, 6400)
UNIFORM = [13+i/16 for i in range(33)]
GEOMETRIC = sorted({14.} | {14.+sgn/(4**k) for k in range(9) for sgn in (-1, 1)})
UNION = UNIFORM + sorted(set(GEOMETRIC) - set(UNIFORM))
PANELS = dict(uniform=UNIFORM, geometric=GEOMETRIC, anchors=UNIFORM[::8])
SOURCES = dict(solver=sha(BASE/"chromatic.py"), driver=sha(Path(__file__)))
EPS = ("0.005", "0.01", "0.02")


def key(p):
    return tuple(p[name] for name in ("panel", "law", "observer", "time", "mode"))


def audit(panel, level):
    check((len(UNIFORM), len(GEOMETRIC), len(UNION)) == (33,19,45), "overlap")
    phases = PANELS[panel]
    k = LEVEL.index(level)
    levels = (k,) if k < 2 else (1, 2)
    expected = {(UNION.index(j), r) for j in phases for r in levels}
    packets, inputs = parents("recurring-apertures-run")
    for path in Path("/parents").glob("*.json"):
        run = json.loads(path.read_bytes())["run"]
        check(run["revision"] == FIELD and not run.get("after"), "field revision")
    rows = {}
    diagnostics = []
    for params, files in packets:
        packet = files["reading.json"]
        check(packet["parameters"] == params, "trial")
        for name in ("compact_field.py", "data/outgoing.json", "prospective.md"):
            check(packet["sources"][name] == sha(BASE/name), "frozen inputs")
        i, r = map(int, params["trial"].split("-"))
        row = packet["row"]
        check((i,r) in expected and row["j"] == UNION[i] and (row["n"],row["m"]) == GRID[r],
              "mesh or phase")
        records = row["records"]
        check(tuple(p["time"] for p in records) == TIMES, "times")
        rows[i,r] = records
        for obs in records:
            t = obs["time"]
            sites = [x for x in range(0,t+1,12) if 4*t <= 100*x <= 11*t]
            for law in ("linear", "thirring"):
                f = obs[law]
                check(f["sites"] == sites and len(sites) == len(f["array"]), "site coordinates")
                if abs(f["charge"]-2.4) > 1e-7 or f["mirror"] > 1e-8 or f["edge"] > 1e-6:
                    diagnostics.append([i,r,t,law])
    check(set(rows) == expected, "incomplete trial set")
    codes = []
    for law, view, mode, h in product(("linear","thirring"), ("fixed","moving","array"),
                                       ("instant","history"), range(len(TIMES))):
        def vector(j, r):
            readings = rows[UNION.index(j),r]
            part = readings[:h+1] if mode == "history" else [readings[h]]
            return [x for o in part for x in
                    (o[law][view] if view == "array" else [o[law][view]])]
        y = [[*vector(j,k)] for j in phases]
        z = [vector(j,1) for j in phases] if k == 2 else None
        block = dict(law=law, observer=view, mode=mode, time=TIMES[h], panel=panel)
        for label, width in zip(EPS, (1,2,4)):
            block[label] = score(y, width, z)
        codes.append(block)
    primary = [dict(law=p["law"], observer=p["observer"], time=p["time"],
                    count=p["0.01"]["count"]) for p in codes if p["mode"] == "history"]
    evidence("summary", dict(sources=SOURCES, inputs=inputs, phases=phases, flags=diagnostics,
                             level=level, panel=panel, primary=primary))
    evidence("exact", dict(codes=codes))
    verdict("gap" if diagnostics else "diagnostic")


def compare():
    packets, inputs = parents(("recurring-chromatic", "recurring-apertures-score"),
                              revision_group=lambda p: bool(p))
    original = next(f for p,f in packets if not p)
    check(original["codes.json"]["panels"] == dict(uniform=UNIFORM, geometric=GEOMETRIC),
          "frozen panels")
    refs = {key(p):p for p in original["codes.json"]["codes"]}
    check(len(refs) == 120, "frozen coverage")
    complete, discrepancies, improvements, counts = set(), [], [], []
    def test(name, pair, value):
        if not pair[0] <= value or (pair[1] is not None and value > pair[1]):
            discrepancies.append([name,pair,value])
        elif pair[0] != pair[1]:
            improvements.append([name,pair,value])
    for params, files in packets:
        if not params:
            continue
        level, panel = params["level"], params["panel"]
        k = LEVEL.index(level)
        d = files["summary.json"]
        check((d["level"],d["panel"],d["phases"],d["sources"]) ==
              (level,panel,PANELS[panel],SOURCES), "colour score source")
        for block in files["exact.json"]["codes"]:
            ref = refs[key(block)]
            check(block["panel"] == panel and (key(block),level) not in complete, "duplicate")
            complete.add((key(block),level))
            for eps in EPS:
                detail = block[eps]
                at = [*key(block),level,eps]
                old = ref[eps]
                pair = old["bounds"][k] if k < 2 else old["fine"]["classes"]
                test(at, pair, detail["count"])
                if k == 2:
                    for side,n in enumerate(detail["sensitivity"]):
                        test(at+[side], old["sensitivity"]["classes"], n)
                counts.append(dict(case=at, count=detail["count"], clique=len(detail["clique"]),
                                   margin=detail["margin"], sensitivity=detail.get("sensitivity")))
    check(complete == set(product(refs,LEVEL)), "incomplete audit")
    flags = original["summary.json"]["flags"]
    evidence("summary", dict(sources=SOURCES, inputs=inputs, flags=flags,
                             disagreements=discrepancies, tightened=improvements, counts=counts))
    verdict("gap" if flags or discrepancies else "pass")


if __name__ == "__main__":
    controls()
    if len(sys.argv) == 1:
        compare()
    else:
        audit(*sys.argv[1:])
