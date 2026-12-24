"""Refit only the selected 104 events, retaining scale, optical and timing alternatives."""

from simulator.job_budget import enter

if __name__ == "__main__":
    enter(exclusive=True)

from fractions import Fraction
import numpy as np
from . import causal_transfer as tx, finite_paths as paths
from .data import save, sha
from .g_return import jsonable

ROOT, tj, p = tx.ROOT, tx.tj, tx.p


def system(data, offsets):
    use = {k: data[k] for k in tx.MAIN}
    labels, a, b = tj.system(use)
    use.update({k: data[k] for k in offsets})
    more, x, s = tj.scan.build({k: data[k] for k in offsets})
    return use, np.r_[labels, np.array(more)], np.vstack([a, x]), np.r_[b, s]


def check(dual, tables, name):
    up = paths.cert.up
    n = len(next(iter(tables.values()))["34"][0])
    v = np.zeros(n)
    c = Fraction(0)
    for k, data in tables.items():
        terms = [(s.split("|", 1)[1], w) for s, w in dual if s.startswith(k + "|")]
        if not terms:
            continue
        y, z = paths.upper(data, terms, name)
        v = up(v + y)
        c += z
    top = up(v + up(float(c * (Fraction(5, 4) if c >= 0 else Fraction(3, 4)))))
    if max(top) >= 0:
        raise ArithmeticError("Unconfirmed exclusion")
    return dict(maximum=max(top), n=len(top), scale=str(c))


def solve(tables, parts, name):
    labels, a, b = map(np.concatenate, zip(*parts))
    if name == "absent":
        idx = np.char.find(labels, "/105:") < 0
        labels, a, b = labels[idx], a[idx], b[idx]
    elif name == "williams":
        for tag, data in tables.items():
            idx = np.flatnonzero(
                np.char.startswith(labels, tag + "|")
                & (np.char.find(labels, "/105:") >= 0)
            )
            x = a[idx]
            paths.pref.replace([k.split("|", 1)[1] for k in labels[idx]], x, data, name)
            a[idx] = x
    t = paths.pref.optimize(labels, a, b)
    if "mix" not in t:
        t["proof"] = check(t["dual"], tables, name)
    return t


def study():
    archive = tx.Archive()
    offsets = archive.offsets
    panels = {str(w): archive.panel(i) for i, w in enumerate(p.WIDTHS)}
    out = dict(code=sha(__file__), inputs=archive.files, index=archive.index, tests={})
    mats = {}
    for k, data in panels.items():
        use, l, a, b = system(data, offsets)
        mats[k] = (use, np.array([k + "|" + v for v in l]), a, b)
    for scope, count in (("primary", 950), ("nearby", 950 + 64 * len(offsets))):
        for tag, keys in [
            *((k, [k]) for k in panels),
            ("pulses", list(panels)[1:]),
            ("all", list(panels)),
        ]:
            tables = {k: mats[k][0] for k in keys}
            parts = [tuple(t[: 2 * count] for t in mats[k][1:]) for k in keys]
            for name in ("williams", "merged", "absent"):
                if name == "absent" and scope == "primary":
                    continue
                t = solve(tables, parts, name)
                if "mix" in t:
                    mix = [(archive.index[i], w) for i, w in t["mix"]]
                    reports = {
                        k: archive.score(data, mix, t["level"], name == "williams")
                        for k, data in panels.items()
                    }
                    t["global_mix"] = mix
                    t["summary"] = {
                        k: [
                            r["total"],
                            r["nearby"]["sum"],
                            r["nearby"]["full"],
                            r["wide"]["sum"],
                        ]
                        for k, r in reports.items()
                    }
                    if name != "absent":
                        if any(
                            reports[k]["total"] != 950
                            or scope == "nearby"
                            and reports[k]["nearby"]["sum"] != 2048
                            for k in keys
                        ):
                            raise ArithmeticError("Fit did not replay")
                    if tag in ("pulses", "all") or name == "williams":
                        save(ROOT / f"fit-{scope}-{tag}-{name}.json", jsonable(reports))
                key = "/".join([scope, tag, name])
                out["tests"][key] = t
                print(
                    key,
                    t.get("level"),
                    len(t.get("mix", [])),
                    t.get("proof", {}).get("maximum"),
                    t.get("summary"),
                    flush=True,
                )
                save(ROOT / "search.json", jsonable(out))


if __name__ == "__main__":
    study()
