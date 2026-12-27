"""Register all phases, excluded bands, free and size controls."""
from .collision_study import D, FILES as BASE
from synthesis.consolidation.world.relational.reflector.batch import run, tests
from . import phase as p

FILES = [*BASE, *(D/f for f in ("collision_study.py", "encounters.json", "phase-plan.md",
         "phase-push.json", "phase.py", "test_phase.py")),
         f"rip_queue/studies/assembly-phase.json", f"rip_queue/recipes/assembly-phase-run.json",
         f"rip_queue/recipes/assembly-phase-score.json"]
SIZES = dict(main=(48, 512), short=(32, 512), long=(64, 768), large=(48, 640))
KEYS = [f"{a}-{u}" for a in (40, 55, 65) for u in range(1, 6)]
PARTS = ["tests", *(s+"-"+k for k in KEYS for s in SIZES), "main-40-0", "main-55-0", "main-65-0"]


def evaluate(part):
    if part == "tests":
        return tests(__package__+".test_phase")
    size, angle, u = part.split("-")
    t, n = SIZES[size]
    return p.trial(n, int(angle)/100, -int(u), t, angle == "55" and u == "2")


def review(rows):
    results = {}
    for key in KEYS:
        trials = {s: rows[s+"-"+key]["trace"] for s in SIZES}
        waves = trials["main"]
        a, b = waves[0], waves[-1]
        mixture, contrast = b["mixture"]["separated"], b["cos"]["separated"]
        results[key] = dict(initial=a["mixture"]["projected"], even=mixture+contrast,
                            odd=mixture-contrast, remote_difference=2*b["cos"]["remote"],
                            contact_difference=2*b["cos"]["contact"], signed=b["sin"]["signed"],
                            by_size={s: 2*r[-1]["cos"]["separated"] for s, r in trials.items()},
                            peak_contact=max(abs(2*r["cos"]["contact"]) for r in waves))
    return dict(flags=[], tests=rows["tests"]["tests"], observations=results,
                checks={k: max(x.get("checks", {}).get(k, 0.) for x in rows.values())
                        for k in sorted({k for x in rows.values() for k in x.get("checks", {})})})


if __name__ == "__main__":
    run("assembly-phase", PARTS, FILES, evaluate, review)
