"""Verify the frozen archive before comparing two distinct direction samplers."""
from importlib import import_module
import json
from pathlib import Path

from synthesis.consolidation.world.relational.reflector.batch import run, tests

DRAFT = "repo.publication.drafts.particle-love"
CHOICE = "foundations.local_dynamics.entanglement.connectivity.choice"
HERE = Path(DRAFT.replace(".", "/"))
OLD = Path(CHOICE.replace(".", "/"))
GAUSSIAN = Path("repo/publication/diligence/signs.json")
PARTS = (["tests", "published", "transfer", "register"]
         + [f"stream-{i}" for i in range(20)] + [f"legacy-{i}" for i in range(8)])
FILES = [
    *(HERE/f for f in ("review-protocol.md", "model.py", "replay.py", "transfer.py",
                       "pair_check.py", "test_model.py", "test_review.py",
                       "tan-figure3.csv", "results.json")),
    *(OLD/f for f in ("events.py", "sampling.py", "kernel.py", "fraction.py",
                      "test_choice.py", "test_fraction.py")),
    *(Path("simulator/lab")/f for f in ("catalogue.py", "validation.py", "specs/register.json",
                                      "specs/source-labels.json", "register_profile.py",
                                      "test_register_profile.py")),
    GAUSSIAN, "simulator/measurement-results.csv", "rip_queue/studies/particle-review.json",
    "rip_queue/recipes/particle-review-run.json", "rip_queue/recipes/particle-review-score.json",
]


def evaluate(part):
    if part == "tests":
        return tests(DRAFT+".test_model", DRAFT+".test_review", CHOICE+".test_choice",
                     CHOICE+".test_fraction", "simulator.lab.test_register_profile")
    if part == "published":
        replay = import_module(DRAFT+".replay")
        results = replay.reproduce()
        replay.verify(replay.archive_view(results), json.loads((HERE/"results.json").read_text()))
        return dict(flags=[], fits_verified=len(results.pop("fits")), **results)
    if part == "transfer":
        scores = import_module(DRAFT+".transfer").run()
        return dict(flags=[r["rho"] for r in scores["scores"]
                           if not r["physical"] or r["records"] != 21], scores=scores)
    if part == "register":
        from simulator.lab.register_profile import profile
        return dict(flags=[], archive=profile())
    kind, i = part.split("-")
    if kind == "legacy":
        return dict(flags=[], block=import_module(CHOICE+".events").run(3, 2, int(i)))
    return dict(flags=[], **import_module(DRAFT+".pair_check").stream(int(i)))


def review(rows):
    events = import_module(CHOICE+".events")
    pair = import_module(DRAFT+".pair_check")
    legacy = events.reduce({("3", "2", str(i)): rows[f"legacy-{i}"]["block"] for i in range(8)})
    original = rows["published"]["event"]
    group = legacy["results"]["3/2"]
    first = group["rows"]["0/2"]
    report = pair.combine([rows[f"stream-{i}"] for i in range(pair.STREAMS)], original)
    flags = report["flags"]
    for k, value in original.items():
        if first[k] != value or first["block_se"][k] != rows["published"]["block_se"][k]:
            flags.append("original "+k)
    if group["local_chsh"] != rows["published"]["local_chsh"]:
        flags.append("CHSH")
    data = json.loads(GAUSSIAN.read_text())["results"]
    gaussian = pair.comparison({k: data["results"][k]["mean"]
                                for k in ("index_changed", "record_changed")},
                               data["pairs"], original)
    return dict(pair_check=report, gaussian=gaussian, flags=flags)


if __name__ == "__main__":
    run("particle-review", PARTS, FILES, evaluate, review)
