"""Paired holdouts, angular stability and fixed sky comparisons after receipt replay."""

import json
from .review import BUILD, MAIN, result


def compare(rows, task):
    # Avoid scoring roundoff between opposite signs with identical power.
    def test(target, refs):
        gains = [
            [min(row[k][j] for k in refs) - row[target][j] for j in (0, 1)]
            for row in rows
        ]
        return dict(
            closure=sum(a > 1e-10 for a, b in gains),
            power=sum(b > 1e-10 for a, b in gains),
            both=sum(min(g) > 1e-10 for g in gains),
        )

    if task == "pattern":
        return {
            k: test("retarded", [k]) for k in ("stationary", "prompt", "drop_delay")
        }
    return {
        k: {
            "fixed": test(k, ["fixed"]),
            "round": test(k, ["round"]),
            "both_controls": test(k, ["round", "fixed"]),
        }
        for k in rows[0]
        if k not in ("round", "fixed")
    }


def radio(task):
    d = result(task)
    n = 90 if task == "pattern" else 102
    out = {}
    for law, choice in d["nominal"].items():
        rows = [r for r in d["paired"] if r["law"] == law]
        if len(rows) != n:
            raise ValueError("paired holdouts")
        (nominal,) = [r for r in rows if choice["parameters"].items() <= r.items()]
        out[law] = dict(
            count=n,
            nominal={k: v[:2] for k, v in nominal["tables"][MAIN].items()},
            comparisons={
                k: compare([r["tables"][k] for r in rows], task)
                for k in nominal["tables"]
            },
        )
    return out


def torsion():
    out = {}
    for law in ("stress", "bare", "unloaded", "oneway"):
        rows = [v for v in result("torsion")["summary"] if v["law"] == law]
        if len(rows) != 90 or any(len(v["difference"]) != 8 for v in rows):
            raise ValueError("torsion mesh")
        out[law] = {
            k: max(v[k] for v in rows)
            for k in (
                "pre_signal",
                "worst_energy",
                "full_energy",
                "loop_error",
                "spin_error",
                "minus_stress",
            )
        }
        out[law].update(
            min_margin=min(v["min_margin"] for v in rows),
            early=sum(v["early_coordinate"] > 0 for v in rows),
            mesh=max(v["difference"][-1] for v in rows),
            relative=max(v["difference"][-1] / v["peak"] for v in rows),
            improving=sum(v["difference"][-1] < v["difference"][-2] for v in rows),
        )
    return out


def sky():
    d = result("sky")
    out = {}
    for name, r in d["results"].items():
        if not name.startswith("0/"):
            continue
        other = d["results"]["1" + name[1:]]
        if abs(r["target"] - other["target"]) > 1e-8:
            raise ValueError(name)
        out[name[2:]] = {
            k: r[k]
            for k in (
                "target",
                "threshold",
                "target_rank",
                "fraction",
                "best_offset_deg",
            )
        }
        out[name[2:]].update(rotation=other["fraction"], step=1 / d["grid_points"])
    return out


if __name__ == "__main__":
    d = dict(
        torsion=torsion(),
        sky=sky(),
        pattern=radio("pattern"),
        variability=radio("variability"),
    )
    (BUILD / "completed.json").write_text(
        json.dumps(d, indent=2, allow_nan=False) + "\n"
    )
    for k in ("torsion", "sky"):
        for n, r in d[k].items():
            print(n, " ".join("%s=%.5g" % (a, b) for a, b in r.items()))
    for k in ("pattern", "variability"):
        for n, r in d[k].items():
            print(
                n,
                {
                    a: tuple((v.get("both_controls", v)).values())
                    for a, v in r["comparisons"][MAIN].items()
                },
            )
