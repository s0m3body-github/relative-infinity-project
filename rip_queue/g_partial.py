"""Cross-check third-shell partial waves against Figure 6, preserving the total."""

import json
import re
import subprocess
import sys
from . import g_marks as marks

ROOT = marks.ROOT


def paper():
    obj = marks.native()["object"]
    src = subprocess.check_output(
        ["qpdf", "--show-object=" + obj, "--filtered-stream-data", marks.PDF], text=True
    )
    s = src.split("1 0 0 RG\n0.393 w []0 d")[1].split("0 0 0 RG\n0.786 w")[0]
    assert (
        "180.932 332.118 m\n338.096 332.118 l\n180.932 476.184 m\n338.096 476.184 l"
        in src
    )
    lines = [
        (float(x), float(y))
        for x, y in re.findall(r"^([0-9.]+) ([0-9.]+) [ml]$", s.split("\nS\n")[0], re.M)
    ]
    squares = [
        (float(x) + float(w) / 2, float(y) + float(h) / 2)
        for x, y, w, h in re.findall(
            r"^([0-9.]+) ([0-9.]+) ([0-9.]+) ([-0-9.]+) re\nS$", s, re.M
        )
    ]
    # The line goes a further 0.026 pt outside the frame after L=15.
    assert len(lines) == 17 and lines[-1][0] > 338.096 and len(squares) == 48
    out = {}
    for name, pairs in [("PECS", lines[:16]), ("CCC", squares[:16])]:
        if (
            max(
                abs(x - 180.932 - j * (338.096 - 180.932) / 15)
                for j, (x, y) in enumerate(pairs)
            )
            > 0.03
        ):
            raise ValueError("Wrong wave index")
        out[name] = [(y - 332.118) * 35 / (476.184 - 332.118) for x, y in pairs]
    return out


def series(scope, k):
    src = json.loads((ROOT / f"terms-{scope}-{k}.json").read_bytes())
    out = {}
    for name, t in src["tests"].items():
        if "background" not in out:
            out["background"] = [
                100 * sum(j[0]) / (t["terms"][0] + src["tail"]) for j in t["j"][:16]
            ]
        out[name] = [100 * sum(map(sum, j)) / t["y"] for j in t["j"][:16]]
    return out


def study(scopes):
    sets = paper()
    for scope in scopes:
        for k in "AH":
            for name, v in series(scope, k).items():
                sets[f"{scope}-{k}/{name}"] = v
    out = {
        name: dict(
            percent=y,
            first=sum(y[:4]),
            middle=sum(y[4:10]),
            rest=100 - sum(y[:10]),
            peak=y.index(max(y)),
            tail=100 - sum(y),
        )
        for name, y in sets.items()
    }
    for name, v in out.items():
        if "/" not in name or "extended" in name or "background" in name:
            print(
                name,
                round(v["first"], 4),
                round(v["middle"], 4),
                round(v["percent"][7], 4),
            )
    (ROOT / "partial.json").write_text(json.dumps(out, indent=2) + "\n")


if __name__ == "__main__":
    study(sys.argv[1:])
