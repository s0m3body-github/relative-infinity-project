"""Audit the old records, then use two silhouettes to predict two held readings."""
from hashlib import sha256
import json
from math import sqrt
from synthesis.consolidation.world.relational.reflector.batch import run, tests
from simulator.present.field import reference
from .launch_study import CASES, D, FILES as LAUNCH, PARTS, evaluate as old_tests
from .push import layers, step
from .radar import fit, reports
from .shape import transfer, width, witnessed

FILES = [*LAUNCH, *(D/f for f in ("launch.json", "launch_study.py", "shape-plan.md",
                                  "follow-push.json", "test_shape.py", "shape.py")),
         f"rip_queue/studies/present-shape.json", f"rip_queue/recipes/present-shape-run.json",
         f"rip_queue/recipes/present-shape-score.json"]
WINDOWS = [(88, 120), (136, 168)]


def measure(c):
    _, before, now = layers(c)
    high = reference(0., c.u, c.a)["threshold"]
    data = [[], [], []]
    original = []
    for tick in range(1, 168*c.n+1):
        before, now = now, step(c, before, now)
        if tick < 88*c.n or 120*c.n < tick < 136*c.n:
            continue
        for i, level in enumerate((high/2, high*.75, high)):
            data[i].extend(witnessed(before[0], now[0], level, tick, c.n))
        original.extend(reports(before[0], now[0], high, tick, c.n))
    digest = sha256(json.dumps(sorted(original, key=lambda x:x.received)).encode()).hexdigest()
    outputs = []
    for start, end in WINDOWS:
        panels = [fit(record, start, end) for record in data]
        z = transfer(panels, high)
        summaries = [{k:panel[k] for k in ("v", "width", "rate", "spread", "count")}
                     if panel else None for panel in panels]
        outputs.append(dict(fit=z, panels=summaries))
    return dict(early=outputs[0], late=outputs[1], replay=digest)


def diagnosis(c, r, audit):
    if not r or abs(r["v"]) >= c.u:
        return None
    scale = sqrt(1-(r["v"]/c.u)**2)
    high = reference(0., c.u, c.a)["threshold"]
    def errors(a):
        w = width(a, c.u*scale, high)
        return dict(width=r["width"]/w-1 if w else None, rate=r["rate"]/(sqrt(1-a*a)*scale)-1)
    return dict(initial=errors(c.a), **{k:errors(z["rest"]["a"]) if z["rest"] else None
                                      for k, z in audit["cuts"].items()})


def evaluate(part):
    if part == "tests":
        prev, added = old_tests("tests"), tests(__package__+".test_shape")
        return dict(tests=prev["tests"]+added["tests"], flags=prev["flags"]+added["flags"])
    c = CASES[part]
    audit = json.loads((D/"launch.json").read_text())["results"][part]
    z = measure(c)
    diag = diagnosis(c, z["late"]["panels"][2], audit)
    return dict(**z, audit=diag, flags=[] if audit["packet_hash"] == z["replay"] else ["digest"])


def review(rows):
    flags, focus = [], {}
    for key in ("long-0-32", "long-1-32"):
        u = CASES[key].u
        z = rows[key]["late"]["fit"]
        focus[key] = z
        if not z or z["width_error"] is None:
            flags.append([key, "missing"])
        else:
            for field, err, bound in [("speed", z["u"]-u, .02), ("rate", z["rate_error"], .005),
                                      ("third", z["width_error"], .01)]:
                if abs(err) >= bound:
                    flags.append([key, field])
    valid = [r["late"]["fit"] for k, r in rows.items() if k != "tests" and r["late"]["fit"]]
    return dict(tests=rows["tests"]["tests"], reconstructed=len(valid), focus=focus, flags=flags)


if __name__ == "__main__":
    run("present-shape", PARTS, FILES, evaluate, review)
