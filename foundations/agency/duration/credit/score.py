"""Aggregate partial-credit evidence across fixed scoring rules and listeners."""

import json
from pathlib import Path
import sys

from . import prefix, witness

PARTS = [n + "-" + m for n in prefix.SIZES for m in witness.RULES]


def evaluate(part, rda, logs):
    name, mode = part.split("-")
    people, templates = prefix.cohort(name, rda, logs)
    rows = [witness.person(p, templates, mode) for p in people]
    missing = prefix.SIZES[name] - len(rows)
    out = {}
    for k in witness.RULES[mode]:
        values = [p[k] for p in rows] + [0] * missing
        out[k] = witness.summary(values)
    if mode == "joint":
        out["records"] = prefix.audit(name, rda, logs)
    return out


def collect(parts):
    if set(parts) != set(PARTS):
        raise ValueError("incomplete study")
    out = {}
    for name in prefix.SIZES:
        group = {}
        for m in witness.RULES:
            group.update(parts[name + "-" + m])
        for a, b in (
            ("5ms", "two"),
            ("20ms", "5ms"),
            ("extra02", "two"),
            ("extra05", "extra02"),
            ("20ms_extra05", "20ms"),
            ("20ms_extra05", "extra05"),
            ("all_lost", "two"),
        ):
            for field in ("mean", "median", "without_max", "exceptions"):
                if group[a][field] > group[b][field] * (1 + 1e-10):
                    raise ValueError(f"{name} {a} increased {field}")
        out[name] = group
    return out


if __name__ == "__main__":
    root = Path(sys.argv[1])
    print(
        json.dumps(
            collect({k: evaluate(k, root, root) for k in PARTS}),
            allow_nan=False,
            indent=2,
            sort_keys=True,
        )
    )
