"""Audit a fixed four-arm hardware run. The controller never receives this log."""

import csv
import json
from math import log, sqrt
from pathlib import Path
import sys

N = 1024
MODES = ("live", "stored", "filter", "cut")
FIELDS = ("trial mode start a_open a_close b_open b_close select_time action_time "
          "return_time end xa xb selector cue action sensed final").split()


def score(xa, xb, cue, final):
    return int(xa != xb) * (1 if cue == final else -1)


def audit(rows):
    totals = {m: dict(n=0, different=0, ones=0, outward=0, signed=0, readout_errors=0)
              for m in MODES}
    first = last = archive_end = 0
    for i, row in enumerate(rows, 1):
        try:
            mode = row[1]
            trial, start, ao, ac, bo, bc, pick, act, read, end, x, y, j, z, action, sensed, final = (
                int(t) for t in (row[:1] + row[2:]))
        except (IndexError, ValueError, TypeError) as exc:
            raise ValueError(f"Bad row {i}") from exc
        if mode not in totals or trial != i or not last < start < pick < act < read < end:
            raise ValueError(f"Invalid order at trial {i}")
        if i == 1:
            first = start
        if mode == "stored":
            if not archive_end < ao < ac < bo < bc < first:
                raise ValueError(f"Reused or late stored exposure at trial {i}")
            archive_end = bc
        elif not start < ao < ac < bo < bc < pick:
            raise ValueError(f"Missing live exposure at trial {i}")
        last = end
        if not {x, y, j, z, action, sensed, final} <= {0, 1} or z != (x, y)[j]:
            raise ValueError(f"Bad selection at trial {i}")
        r = totals[mode]
        r["n"] += 1
        r["different"] += x != y
        r["ones"] += final
        r["outward"] += score(x, y, z, action)
        r["signed"] += score(x, y, z, final)
        r["readout_errors"] += sensed != final

    # Two-sided Hoeffding bound with simultaneous coverage for the four final outputs.
    pad = sqrt(2*log(2*len(MODES)/0.01)/N)
    for name, r in totals.items():
        if r["n"] != N:
            raise ValueError(f"Expected {N} trials for {name}")
        r["signed_mean"] = r.pop("signed")/N
        r["outward_mean"] = r.pop("outward")/N
        r["lower"] = max(0., abs(r["signed_mean"]) - pad)
    return totals


def read(path):
    with Path(path).open(newline="", encoding="utf-8") as f:
        rows = csv.reader(f)
        if next(rows, []) != FIELDS:
            raise ValueError("Expected header " + ",".join(FIELDS))
        return audit(rows)


if __name__ == "__main__":
    print(json.dumps(read(sys.argv[1]), indent=2))
