"""Distinguish a consistent pilot history from a reliable future channel."""
from .batch import plain, submit, tests
from .custody_study import PARTS, SETTINGS
from .switch import experiment


def evaluate(k):
    if k == "tests":
        return tests("foundations.agency.preservation.test_switch",
                     "foundations.agency.preservation.test_ties")
    a = tuple(map(int, k[1:]))
    b = a if k[0] == "m" else (8, 8)
    examples, summary, flags = {}, {}, []
    for burn in (False, True):
        for copy in (False, True):
            code = ("allow" if burn else "safe")+str(int(copy))
            counts = dict(cases=0, strict=0, harmed=0, positive_cut=0, recovered=0,
                          full=0, gain=0, loss=0, overlap=0)
            for h, p in SETTINGS:
                z = experiment(a, b, h, p, copy, burn)
                tag = str(h)+"_"+str(p)
                skip, late, intact = z["skip"], z["late"], z["intact"]
                counts["cases"] += 1
                if not skip[0] <= late[0] <= intact[0]:
                    flags.append([code, tag])
                if z["cut"] is not None:
                    counts["strict"] += 1
                    counts["harmed"] += int(z["frozen"][0] < skip[0])
                    counts["positive_cut"] += int(z["cut"] > 0)
                    if late[0] > skip[0]:
                        counts["recovered"] += 1
                        counts["full"] += int(late[0] == intact[0])
                        change = ("gain" if late[1] > skip[2] else
                                  "loss" if late[2] < skip[1] else "overlap")
                        counts[change] += 1
                    examples[code, tag] = z
            summary[code] = counts
    return plain(dict(summary=summary, examples=examples, flags=flags))


def review(rows):
    flags = [k for k in PARTS if rows[k]["flags"]]
    report = {}
    for group, base in rows["f54"]["summary"].items():
        report[group] = {field: sum(rows[k]["summary"][group][field] for k in PARTS)
                         for field in base}
    return dict(flags=flags, tests=rows["tests"]["tests"], report=report)


if __name__ == "__main__":
    submit("keepswitch", PARTS, ["keepsign.json", "body-plan.md", "custody-plan.md",
           "ties-plan.md", "reset-plan.md", "reserves.py", "custody.py", "custody_study.py",
           "ties.py", "test_ties.py", "switch.py", "test_switch.py", "keepties.json",
           "../lifetime/planner.py"], evaluate, review)
