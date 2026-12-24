"""Recover measured histogram outlines, uncertainty bars and width markers from author PDFs."""

import argparse
import csv
import hashlib
from pathlib import Path

import pymupdf

DIGEST = {
    "figure4.pdf": "428496387a5013a8719b5bbdfd99a07ecce2e333be6d749805a3b5e640db39f5",
    "Fig1.pdf": "ac2f00202d12db652713b3897dbb652fcdfdd4e17b7814a780b418d46265c475",
    "Fig2.pdf": "2f2e6b2fa0bd82d423a86e591e56c40afd40b03d9a4868b2da0ed5decb5d97b2",
    "Fig3.pdf": "01a9a5b5b1f3a32fe0fd9823ebd990e3c7dbc2f43ae23800fb6632eeda6e1ed2",
    "Fig4.pdf": "fddd66b3e429d2cc8fc9c98404c5ee010ffb09e18a121e57cb6cb8c243ce492b",
}


def paths(path):
    assert hashlib.sha256(path.read_bytes()).hexdigest() == DIGEST[path.name]
    with pymupdf.open(path) as doc:
        return doc[0].get_drawings()


def write(path, rows):
    with path.open("w") as f:
        w = csv.DictWriter(f, rows[0].keys(), lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def run(root, out):
    out.mkdir(parents=True, exist_ok=True)
    rows = []
    for fig, c0, scale, labels, sort_axis in [
        (1, 0.424, 153 / 0.45, ["1D", "1E", "1G"], "x0"),
        (3, 0.2751, 77.334 / 0.3, ["3a", "3f", "3b", "3e", "3c", "3d"], "y1"),
        (4, 0.231, 394.74 / 0.5, ["4B"], "x0"),
    ]:
        ps = paths(root / f"Fig{fig}.pdf")
        outlines = sorted(
            (
                p
                for p in ps
                if p["color"]
                and abs(p["color"][0] - c0) < 0.001
                and 13 <= len(p["items"]) <= 26
            ),
            key=lambda p: getattr(p["rect"], sort_axis),
        )
        assert len(outlines) == len(labels)
        for p, label in zip(outlines, labels, strict=True):
            base = p["rect"].y1
            bars = []
            for kind, a, b in p["items"]:
                if abs(a.y - b.y) < 0.02 and b.x - a.x > 4:
                    bars.append(((a.x + b.x) / 2, a.y))
            assert len(bars) == (13 if fig == 4 else 7)
            for j, (x, y) in enumerate(bars):
                caps = [
                    o["rect"].y0
                    for o in ps
                    if len(o["items"]) == 1
                    and o["color"]
                    and max(o["color"]) < 0.2
                    and 4 < o["rect"].width < 10
                    and o["rect"].height < 0.02
                    and abs((o["rect"].x0 + o["rect"].x1) / 2 - x) < 0.15
                    and abs(o["rect"].y0 - y) < 25
                ]
                # In a zero-height bin there may be no distinguishable uncertainty.
                se = (max(caps) - min(caps)) / (2 * scale) if len(caps) >= 2 else None
                rows.append(
                    {
                        "panel": label,
                        "site": j - len(bars) // 2,
                        "observed": round((base - y) / scale, 6),
                        "se": round(se, 6) if se else "",
                    }
                )
    write(out / "karski.csv", rows)
    ps = paths(root / "Fig2.pdf")
    rows = []
    for p in ps:
        r = p["rect"]
        if (
            p["type"] in ("f", "fs")
            and len(p["items"]) == 4
            and abs(r.width - 12.24) < 0.03
            and abs(r.height - 12.24) < 0.03
        ):
            x, y = (r.x0 + r.x1) / 2, (r.y0 + r.y1) / 2
            n = round(4 + (x - 124.03) / 18.25)
            rows.append(
                {
                    "protocol": "coherent" if p["fill"][0] > 0.5 else "random",
                    "steps": n,
                    "width_steps": round((441.75 - y) * 12 / (441.75 - 30.06), 5),
                }
            )
    assert len(rows) == 16
    write(out / "widths.csv", rows)
    ps = paths(root / "robens/figure4.pdf")
    rows = []
    for p in ps:
        if p["type"] != "fs" or len(p["items"]) != 4 or p["rect"].width > 4:
            continue
        r = p["rect"]
        x, y = (r.x0 + r.x1) / 2, (r.y0 + r.y1) / 2
        err = [
            o["rect"] for o in ps if len(o["items"]) == 1 and o["color"] == p["color"]
        ]
        sy = max(
            r.height
            for r in err
            if abs(r.x0 - x) < 0.1 and abs((r.y0 + r.y1) / 2 - y) < 0.03
        )
        sx = max(
            (
                r.width
                for r in err
                if abs(r.y0 - y) < 0.02 and abs((r.x0 + r.x1) / 2 - x) < 0.1
            ),
            default=0,
        )
        rows.append(
            {
                "angle_pi": round((x - 32.34) / (2 * (135.61 - 32.34)) * 6) / 6,
                "K": round(1 + (115.05 - y) / 111.86, 6),
                "stat_se": round(sy / 2 / 111.86, 6),
                "angle_sys_pi": round(sx / 2 / 206.54, 6),
            }
        )
    assert len(rows) == 6
    write(out / "robens.csv", sorted(rows, key=lambda r: r["angle_pi"]))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("root", type=Path)
    p.add_argument("--out", type=Path, default=Path("build/karski/data"))
    a = p.parse_args()
    run(a.root, a.out)
