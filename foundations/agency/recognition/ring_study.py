"""Audit spontaneous contact maps by independent, post-formation payload transport."""
from pathlib import Path
from synthesis.consolidation.world.relational.reflector.batch import run, tests
from . import ring as r

D = Path(__file__).parent
FILES = [*(D/f for f in ("__init__.py", "protocol.md", "ring-plan.md", "extensions-push.json",
         "ring.py", "test_ring.py", "tracking.json", "returns.json")),
         f"rip_queue/studies/agency-ring.json", f"rip_queue/recipes/agency-ring-run.json",
         f"rip_queue/recipes/agency-ring-score.json"]
PARTS = ["tests", "init-4", "init-6", "init-8",
         *(f"{n}-{b}-{k}" for n in r.SIZES for b in r.WIDTHS for k in r.KINDS)]


def evaluate(part):
    if part == "tests":
        return tests(__package__+".test_ring")
    if part.startswith("init-"):
        return r.initial(int(part[5:]))
    n, b, mode = part.split("-")
    return r.batch(int(n), int(b), mode)


def review(rows):
    flags, totals = [], {}
    for n in r.SIZES:
        for b in r.WIDTHS:
            prefix = f"{n}-{b}-"
            live = rows[prefix+"live"]
            copy = rows[prefix+"copy"]
            for key in ("before", "after", "lost", "erased", "probes_to_16"):
                if not all(rows[prefix+k][key] == copy[key] for k in ("ignore", "known")):
                    flags.append([prefix, key, "identical offers"])
            if not (live["before"]["1"]["links"] == copy["before"]["1"]["links"]
                    and live["before"]["16"]["partial"] and copy["before"]["16"]["false_claims"]
                    and rows[prefix+"redraw"]["lost"]):
                flags.append([prefix, "control"])
            for kind in r.KINDS:
                case = rows[prefix+kind]
                v = case["before"]["16"]
                d = case["after"]["32"]
                totals[prefix+kind] = [v[k] for k in ("links", "isolated", "partial", "all_correct",
                                                         "false_claims", "settled")]
                totals[prefix+kind] += [case["lost"], case["erased"], d["diff"], d["recovered"],
                                        d["crossings"], d["changed_after_cut"]]
    return dict(flags=flags, tests=rows["tests"]["tests"], lanes=r.LANES, totals=totals,
                columns=["links", "isolated", "partial", "all_correct", "false_claims", "settled",
                         "lost", "erased", "different", "recovered", "crossings", "crossings_cut"])


if __name__ == "__main__":
    run("agency-ring", PARTS, FILES, evaluate, review)
