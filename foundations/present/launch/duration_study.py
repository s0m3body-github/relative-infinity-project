"""Retain both instruments on each trajectory and compare at fixed rest shape."""
from synthesis.consolidation.world.relational.reflector.batch import run, tests
from .shape_study import D, FILES as SHAPE, evaluate as test_shape
from .duration import observe, score
from .push import Trial

FILES = [*SHAPE, *(D/f for f in ("shape_study.py", "shape.json", "phase.json",
                                "phase.py", "test_phase.py", "gentle-plan.md", "long-push.json",
                                "duration.py", "test_duration.py")),
         f"rip_queue/studies/present-duration.json", f"rip_queue/recipes/present-duration-run.json",
         f"rip_queue/recipes/present-duration-score.json"]
LENGTHS = (56, 112, 224, 448)
N = (8, 16, 32)
MODES = ("right", "rest", "slower", "restslow", "fragile", "restsmall", "left", "linear",
         "plus", "minus")
PARTS = ["tests", *(f"{mode}-{d}-{n}" for d in LENGTHS for n in N for mode in MODES)]


def evaluate(part):
    if part == "tests":
        first = test_shape("tests")
        second = tests(__package__+".test_phase", __package__+".test_duration")
        return dict(tests=first["tests"]+second["tests"], flags=first["flags"]+second["flags"])
    mode, d, n = part.split("-")
    c = Trial(int(n), length=int(d), energy=0 if mode.startswith("rest") else .2,
              u=.9 if mode in ("slower", "restslow") else 1.,
              a=.3 if mode in ("fragile", "restsmall") else .4,
              g=3 if mode in ("plus", "minus") else 10)
    r = observe(c, mode)
    return dict(**r, flags=[] if r["retained"] else ["no track"])


def review(rows):
    flags, table = [], {}
    for d in LENGTHS:
        for n in N:
            key = f"-{d}-{n}"
            for mode in MODES:
                if mode.startswith("rest"):
                    continue
                rest = dict(slower="restslow", fragile="restsmall").get(mode, "rest")
                table[mode+key] = {sensor:score(rows[mode+key], rows[rest+key],
                                              .9 if mode == "slower" else 1., sensor)
                                   for sensor in ("old", "retained")}
            for l, r in (("plus", "minus"), ("right", "left")):
                if abs(rows[l+key]["kick"]+rows[r+key]["kick"]) > 1e-8:
                    flags.append(["reflection", d, n, l])
    for name in ("right", "slower"):
        key = name+"-448-32"
        panel = table[key]["retained"]
        if not panel or panel["v"] <= .05 or abs(panel["rate"]) >= .005 or abs(panel["width"]) >= .02:
            flags.append([name, "long drive"])
        if rows[key]["loss"]["12"] >= rows[name+"-56-32"]["loss"]["12"]:
            flags.append([name, "charge"])
    if abs(rows["plus-448-32"]["kick"]) >= abs(rows["plus-56-32"]["kick"]):
        flags.append("steering")
    return dict(tests=rows["tests"]["tests"], readings=table, flags=flags)


if __name__ == "__main__":
    run("present-duration", PARTS, FILES, evaluate, review)
