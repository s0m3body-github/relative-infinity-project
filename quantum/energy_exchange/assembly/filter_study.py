"""Preserve the energy detuning and finite bandwidth controls."""
from synthesis.consolidation.world.relational.reflector.batch import run, tests
from .node_study import D, FILES as BASE
from . import energy_filter as f

FILES = [*BASE, *(D/x for x in ("node_study.py", "nodes.json", "filter-plan.md",
         "filter-push.json", "energy_filter.py", "test_filter.py")),
         f"rip_queue/studies/assembly-filter.json", f"rip_queue/recipes/assembly-filter-run.json",
         f"rip_queue/recipes/assembly-filter-score.json"]
SIZES = dict(main=(96, 1024), short=(72, 768), large=(96, 1152), far=(124, 1280), detune=(96, 1024))
KEYS = [f"{s}-{w}" for s in ("main", "short") for w in (20, 12, 8, 5)]+["large-5", "far-5", "detune-5"]
PARTS = ["tests", "local", *(k+"-"+d for k in KEYS for d in f.LAWS)]


def evaluate(part):
    if part == "tests":
        return tests(__package__+".test_filter")
    if part == "local":
        pts = [(1.6, -.9, -.7), (1.3, -.4, .6), (2.1, -1.35, -1.2), (-.2, 1.7, -1.5)]
        waves = [f.local(k, u, law) for k in pts for u in (-2, 1, 3) for law in f.LAWS]
        direct = {law: f.direct(14, law) for law in f.LAWS}
        err = max(*direct.values(), *(max(x["error"], x["elsewhere"]) for x in waves))
        return dict(waves=waves, direct=direct, error=err, flags=["local"] if err > 1e-10 else [])
    size, width, law = part.split("-")
    t, n = SIZES[size]
    return f.trial(n, t, -1.65 if size == "detune" else -2., int(width)/100, law)


def review(rows):
    results = {}
    for key in KEYS:
        trials = {d: rows[key+"-"+d]["trace"] for d in f.LAWS}
        last = {d: r[-1]["separated"] for d, r in trials.items()}
        results[key] = dict(last=last, initial=trials["plain"][0]["projected"],
                            shift=last["shift"]/last["plain"], hop=last["hop"]/last["plain"],
                            moments=rows[key+"-plain"]["energy"],
                            drift=max(abs(r[-2]["separated"]-r[-1]["separated"]) for r in trials.values()))
    return dict(flags=[], tests=rows["tests"]["tests"], local=rows["local"]["error"], comparison=results,
                checks={k: max(x.get("checks", {}).get(k, 0.) for x in rows.values())
                        for k in ("tail", "invariant", "reverse")})


if __name__ == "__main__":
    run("assembly-filter", PARTS, FILES, evaluate, review)
