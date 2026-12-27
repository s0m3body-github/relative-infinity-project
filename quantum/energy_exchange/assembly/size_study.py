"""Hold flight and spectrum fixed while moving the relative-coordinate seam."""
import json
from synthesis.consolidation.world.relational.reflector.batch import run
from .limit_study import D, FILES as BASE
from . import energy_filter as f

FILES = [*BASE, D/"limit_study.py", D/"limit.json",
         f"rip_queue/studies/assembly-size.json", f"rip_queue/recipes/assembly-size-run.json",
         f"rip_queue/recipes/assembly-size-score.json"]
SIZES = dict(middle=(1536, 144, -2., .035, "near-35", "limit.json"),
             large=(1792, 144, -2., .035, "near-35", "limit.json"),
             away=(1536, 96, -1.65, .05, "detune-5", "filter.json"))
PARTS = [s+"-"+d for s in SIZES for d in f.LAWS]


def evaluate(part):
    s, law = part.split("-")
    return f.trial(*SIZES[s][:4], law)


def review(rows):
    results = {}
    for part, x in rows.items():
        s, law = part.split("-")
        _, t, e0, width, original, file = SIZES[s]
        prev = json.loads((D/file).read_text())["results"][original+"-"+law]
        a, b = prev["trace"], x["trace"]
        if (prev["law"], prev["t"], prev["e0"], prev["width"]) != (law, t, e0, width):
            raise ValueError("unmatched control")
        results[part] = dict(prior_seam=max(z["seam"] for z in a), seam=max(z["seam"] for z in b),
                             prior=a[-1]["separated"], weight=b[-1]["separated"],
                             difference=b[-1]["separated"]-a[-1]["separated"],
                             relative=b[-1]["separated"]/a[-1]["separated"]-1,
                             remote_change=b[-1]["remote"]-a[-1]["remote"])
    return dict(flags=[], comparisons=results,
                checks={k: max(x["checks"][k] for x in rows.values()) for k in ("tail", "invariant")})


if __name__ == "__main__":
    run("assembly-size", PARTS, FILES, evaluate, review)
