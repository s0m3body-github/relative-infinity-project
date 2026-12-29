"""One verification ledger for the clock identities and calibration manuscript."""

from itertools import product
import json
from pathlib import Path
import re
import subprocess
import sys

from . import mechanics as m, polynomial

ROOT = Path("synthesis/consolidation/world/relational/observer")
KIT = ROOT / "calibration"
SCRIPTS = {
    "kit": KIT / "check.py",
    "supplement": KIT / "check_snapshot.py",
    "supplied": ROOT / "snapshot_supplied.py",
}
STEPS = (128, 256)
ENDS = (1041070, 1041074, 1041078)
PARTS = [
    "identities",
    "critical",
    *SCRIPTS,
    *[f"bank-{q}-{s}" for q, s in product(m.CAPS, STEPS)],
    *[f"cycles-{q}-{b}" for q, b in product(m.CAPS, ENDS)],
    *[f"fixed-{s}" for s in STEPS],
]


def evaluate(part):
    if part == "identities":
        return polynomial.verify()
    if part == "critical":
        return m.contact_control()
    if part in SCRIPTS:
        output = subprocess.check_output(
            [sys.executable, "-I", "-S", str(SCRIPTS[part])], text=True
        )
        if part == "kit":
            return dict(
                rows=[
                    line
                    for line in output.splitlines()
                    if line.startswith(("sample", "tenths ppm"))
                ],
                unfinished="unfinished" in output,
            )
        return dict(passed="PASS" in output, lines=output.strip().splitlines()[-4:])
    name, *args = part.split("-")
    return {"bank": m.bank, "cycles": m.suffixes, "fixed": m.fixed}[name](
        *map(int, args)
    )


def collect(rows):
    if set(rows) != set(PARTS):
        raise ValueError("incomplete audit")
    flags = []

    def expect(condition, key):
        if not condition:
            flags.append(key)

    for section, entries in rows["identities"].items():
        expect(all(entries.values()), section)
    for name in ("supplement", "supplied"):
        expect(rows[name]["passed"], name)
    c = rows["critical"]
    expect(
        c["passed"]
        and c["reflected"]
        and c["critical_exit"] == 0
        and c["critical_error"] < 1e-7,
        "critical",
    )
    source = (KIT / "manuscript.typ").read_text()
    table = []
    margins = []
    for q in m.CAPS:
        line = next(l for l in source.splitlines() if l.startswith(f"[{q}],"))
        values = re.findall(r"\[([\d,/]+)\]", line)
        gains, states = map(lambda z: int(z.replace(",", "")), values[1:3])
        counts = [[int(z.split("/")[k]) for z in values[3:]] for k in (0, 1)]
        for beta in ENDS:
            key = f"cycles-{q}-{beta}"
            v = rows[key]
            expect(
                (v["starts"], v["states"], v["distinct"]) == (gains, states, states),
                key,
            )
        for s in STEPS:
            key = f"bank-{q}-{s}"
            v = rows[key]
            expect(v["counts"] == counts and v["order_defect"] < 1e-5, key)
            margins.append(v["minimum_margin"])
            if q == 1024:
                expect(
                    v["unfinished_at_ten"]
                    and v["closest_station"] == 174
                    and abs(v["at_ten"] - 0.29566600572) < 0.0001,
                    key + "-174",
                )
        table.extend(f"sample {i} {v}" for i, v in enumerate(counts))
    expect(
        rows["kit"]["rows"][:10] == table
        and len(rows["kit"]["rows"]) == 16
        and rows["kit"]["unfinished"],
        "paper",
    )
    for s in STEPS:
        v = rows[f"fixed-{s}"]
        expect(
            v["identical"]
            and v["all_exited"]
            and min(v["single_bank"]) > 0.2
            and max(v["two_banks"]) < 0.2,
            f"fixed-{s}",
        )
    return dict(flags=flags, closest_evaluated_boundary=min(margins), results=rows)


if __name__ == "__main__":
    print(
        json.dumps(collect({k: evaluate(k) for k in PARTS}), indent=2, sort_keys=True)
    )
