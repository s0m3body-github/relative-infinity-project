"""Compare longer monochromatized incoming packets with the limiting flux ratio."""
from synthesis.consolidation.world.relational.reflector.batch import run
from .filter_study import D, FILES as BASE
from . import energy_filter as f

FILES = [*BASE, *(D/x for x in ("filter_study.py", "filter.json", "bandwidth.md",
         "limit-plan.md", "limit-push.json")),
         f"rip_queue/studies/assembly-limit.json", f"rip_queue/recipes/assembly-limit-run.json",
         f"rip_queue/recipes/assembly-limit-score.json"]
SIZES = dict(near=(144, 1280), far=(176, 1536))
WIDTHS = (60, 50, 40, 35)
KEYS = [f"{s}-{w}" for s in SIZES for w in WIDTHS]
PARTS = [k+"-"+d for k in KEYS for d in f.LAWS]


def evaluate(part):
    size, width, law = part.split("-")
    t, n = SIZES[size]
    return f.trial(n, t, -2., int(width)/1000, law)


def review(rows):
    results = {}
    for key in KEYS:
        trials = {d: rows[key+"-"+d] for d in f.LAWS}
        x = trials["hop"]
        w, m = x["width"], x["energy"]
        last = {d: r["trace"][-1]["separated"] for d, r in trials.items()}
        ratio = last["hop"]/last["shift"]
        results[key] = dict(last=last, ratio=ratio, leading=3*w*w/16,
                            normalized=16*ratio/(3*w*w), moment_ratio=16*ratio*m["second"]/m["fourth"],
                            initial=x["trace"][0]["projected"], hop_late=x["trace"][1]["separated"],
                            hop_contact=x["trace"][-1]["remote"], hop_fraction=last["hop"]/last["plain"],
                            seam=max(t["seam"] for r in trials.values() for t in r["trace"]))
    return dict(flags=[], comparison=results,
                checks={k: max(x["checks"][k] for x in rows.values()) for k in ("tail", "invariant")})


if __name__ == "__main__":
    run("assembly-limit", PARTS, FILES, evaluate, review)
