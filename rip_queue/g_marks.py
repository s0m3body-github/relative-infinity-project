"""Audit printed bar centers in the original vector stream of Figure 5."""

from pathlib import Path
import json
import re
import subprocess
import sys
import hashlib

ROOT = Path("build/g-channel")
PDF = Path("build/hydrogen-material-channels/williams2006-n3.pdf")


def edge():
    t = json.loads((ROOT / "parents.json").read_bytes())["rows"][17]
    assert t["orbital"] == "3s"
    return 2 * t["upper"] - t["observed"]


def native():
    digest = hashlib.sha256(PDF.read_bytes()).hexdigest()
    if digest != (ROOT / "third.sha256").read_text().split()[0]:
        raise ValueError("Figure source changed")
    pages = subprocess.check_output(["qpdf", "--show-pages", PDF], text=True)
    obj = re.search(r"page 10: .*?\n  content:\s+(\d+) 0 R", pages)[1]
    src = subprocess.check_output(
        ["qpdf", "--show-object=" + obj, "--filtered-stream-data", PDF], text=True
    )
    xy = re.findall(
        r"^([\d.]+) ([\d.]+) m\n\1 ([\d.]+) l$",
        src.split("/GS2 gs", 1)[1].split("\nS\n", 1)[0],
        re.M,
    )
    marks = [
        (float(c), float(y))
        for x, c, y in xy
        if abs(float(x) - 281.2) < 0.1 and float(c) > 689
    ]
    (center, tip), (origin, bottom) = marks
    if not bottom < center < tip or origin != center:
        raise ValueError("3s mark")
    stroke = float(re.findall(r"([\d.]+) w\b", src.split("281.247 704.806 m")[0])[-1])
    zero, step = [
        float(y)
        for y in re.findall(r"^189.626 ([\d.]+) m\n194.593 \1 l$", src, re.M)
        if 680 < float(y) < 720
    ]
    rate = 0.05 / (step - zero)
    return dict(
        pdf=digest,
        object=obj,
        stroke=stroke,
        zero=zero,
        step=step,
        rate=rate,
        center=center,
        tip=tip,
        bottom=bottom,
        observed=rate * (center - zero),
        upper=rate * (tip - zero),
        lower=rate * (bottom - zero),
        edge=rate * (2 * tip - center - zero),
    )


def needed(r, y):
    return (y / 1.25 - r["edge"]) / (2 * r["rate"])


def report(scope):
    r = native()
    data = dict(native=r, original=edge(), difference=r["edge"] - edge(), tests={})
    for k in "AH":
        tests = {}
        for prefix in ("", "seventh-"):
            tests.update(
                json.loads((ROOT / f"{prefix}{scope}-{k}.json").read_bytes())["tests"]
            )
        rows = data["tests"][k] = {}
        for name, t in tests.items():
            y = t["third"]["prediction"][17]
            delta = needed(r, y)
            rows[name] = dict(
                y=y,
                original=y / edge(),
                native=y / r["edge"],
                move=delta,
                half_stroke=2 * delta / r["stroke"],
            )
        print(
            scope,
            k,
            min(x["move"] for x in rows.values()),
            max(x["move"] for x in rows.values()),
        )
    (ROOT / f"marks-{scope}.json").write_text(json.dumps(data, indent=2) + "\n")


if __name__ == "__main__":
    for scope in sys.argv[1:]:
        report(scope)
