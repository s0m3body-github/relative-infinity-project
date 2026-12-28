"""Carry the order test from precomputed flights to a nonlinear field."""
from itertools import product
import json
import re
from synthesis.consolidation.world.relational.reflector.batch import run, tests
from .access_study import D, FILES as ACCESS, evaluate as replay
from .stencil import cone, overwritten

FILES = [*ACCESS, *(D/f for f in ("access_study.py", "access.json", "train.html", "stencil-plan.md",
                                  "stencil-push.json", "test_stencil.py", "stencil.py")),
         f"rip_queue/studies/present-stencil.json", f"rip_queue/recipes/present-stencil-run.json",
         f"rip_queue/recipes/present-stencil-score.json"]
CASES = list(product((8, 64), (-.6, .6), (1., .9), (.3, .4), (0., .25), (4, 20)))
PARTS = ["tests", "view", *("cone"+str(i) for i in range(len(CASES)))]


def view():
    html = (D/"train.html").read_text()
    data = json.loads((D/"train.json").read_text())["results"]
    source = data["reference"]
    flags = []
    for key in ("direct", "A", "B", "rigid", "reset"):
        body = re.search(f'<output class="{key}">(.*?)</output>', html)[1]
        left, right = [row[key] for row in source["impact"]]
        diff = right-left
        label = f"{diff:+.6f}" if abs(diff) > 1e-10 else "0.000000"
        if (f"Rear {left:.6f} · Front {right:.6f}" not in body or
                f"<strong>{label.replace('-', '−')} µs" not in body):
            flags.append(key)
    for name, frame in zip("ptb", source["frames"]):
        body = re.search(f'<figure class="{name}">(.*?)</figure>', html, re.S)[1]
        for k, s in (("Rear", "-1"), ("Front", "1")):
            if k+" %.2f" % frame["walls"][s]["hit"][0] not in body:
                flags.append(name)
        if "Return %.2f" % frame["echo"] not in body:
            flags.append(name)
    for i, snap in enumerate(data["inspection"]["snapshots"]):
        display = snap["clocks"]["direct"][0]
        if f'<aside class="s{i}"><strong>Every display reads {display:.2f}.' not in html:
            flags.append(i)
    for key in re.findall('<input id="(.*?)"', html):
        if f'for="{key}"' not in html or f'#{key}:checked~.{key}' not in html:
            flags.append(key)
    return dict(flags=flags)


def evaluate(part):
    if part == "tests":
        base, here = replay("tests"), tests(__package__+".test_stencil")
        return dict(tests=base["tests"]+here["tests"], flags=base["flags"]+here["flags"])
    if part == "view":
        return view()
    n, v, u, a, kick, depth = CASES[int(part[4:])]
    z = cone(n, v, u, a, kick, depth)
    bad = overwritten(n, u)
    ok = (z["error"] < 1e-12 and bad["safe"] == [0, 0] and bad["forward"][0] == 0
          and bad["forward"][1] > 0 and bad["forward"] == bad["backward"][::-1])
    return dict(n=n, v=v, u=u, a=a, kick=kick, depth=depth, **z,
                sweep=bad, flags=[] if ok else ["support"])


def review(rows):
    runs = [r for k, r in rows.items() if k.startswith("cone")]
    return dict(tests=rows["tests"]["tests"], worst=max(r["error"] for r in runs),
                sites=sum(r["events"] for r in runs), small=rows["cone0"]["all"], signal=rows["cone0"]["sweep"], flags=[])


if __name__ == "__main__":
    run("present-stencil", PARTS, FILES, evaluate, review)
