"""Reconcile both workers with independent checks and save the signed records."""

import csv
from decimal import Decimal, ROUND_FLOOR, ROUND_CEILING
from hashlib import sha256
import json
from math import exp, hypot, log1p
from pathlib import Path
from socket import gethostname

from . import bounds, experiment, field, solar

HERE = Path(__file__).parent
OUTPUT = Path("build/field-and-observer/research")


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def read_workers():
    for line in (OUTPUT / "worker.sha256").read_text().splitlines():
        expected, name = line.split()
        assert digest(Path(name)) == expected
    data = {}
    for file, node, branch, count in (
        ("brain-d1", 1, "geometry", 3321),
        ("brain-d2", 2, "response", 1025),
        ("joint", 1, "joint", 72),
        ("trace", 2, "trace", 2860),
        ("rays", 1, "rays", 16),
        ("limits", 2, "limits", 7625),
    ):
        record = json.loads((OUTPUT / (file + ".json")).read_text())
        assert record["host"] == f"brain-d{node}" and record["branch"] == branch
        if "target" in record:
            assert (
                max(abs(x - y) for x, y in zip(record["target"], experiment.target()))
                < 1e-14
            )
        rows = record["rows"]
        assert len(rows) == count
        assert not any(
            "failure" in r for r in rows
        ), "retain and inspect unbracketed points"
        data[branch] = rows
    return data


def verify_inputs(rows):
    """Check R and acceleration from the dimensional parameters on Brain."""
    R, T, A, _ = experiment.target()
    dr = da = 0.0
    for r in rows:
        k, d, p, u, b, s = (r[key] for key in ["k", "d", "p", "u", "b", "s"])

        def ruler(z):
            v = u * ((1 - p) / hypot(1, z) + p / hypot(1, z / d))
            return exp(log1p(k * v) / k if k else v)

        h = ruler(b)
        slope = (
            u
            * b
            * ((1 - p) / (1 + b * b) ** 1.5 + p / d**2 / (1 + (b / d) ** 2) ** 1.5)
        )
        dr = max(dr, abs(h / ruler(0) - R))
        da = max(da, abs(slope / h ** (1 + k) / s - A))
    return dict(ratio=dr, acceleration=da)


def crosscheck(data):
    summary = {}
    for branch in ("geometry", "response", "joint"):
        rows = data[branch]
        fit = verify_inputs(rows)
        if branch == "joint":
            fit.update(max_tide_error=max(abs(r["tide_difference"]) for r in rows))
        else:
            control = [
                r for r in rows if r["k"] == 1 and (r["d"] == 1 or r["p"] in (0, 1))
            ]
            free = [r for r in rows if r["k"] != 1 or (r["d"] != 1 and 0 < r["p"] < 1)]
            fit.update(
                controls=len(control),
                max_control_error=max(abs(r["tide_difference"]) for r in control),
                min_nontrivial_difference=min(abs(r["tide_difference"]) for r in free),
                largest_tide_refinement=max(r["refinement"]["tide"] for r in rows),
                largest_echo_refinement=max(r["echo_error"] for r in rows),
            )
        summary[branch] = dict(count=len(rows), **fit)

    trace = data["trace"]
    summary["trace"] = dict(
        count=len(trace),
        max_errors=[
            max(abs(r["estimates"][i] - r["k"]) for r in trace) for i in range(3)
        ],
    )
    limits = {(r["n"], r["centiseconds"]): r for r in data["limits"]}
    assert len(limits) == 7625
    for r in data["rays"]:
        bound = limits[r["n"], r["centiseconds"]]
        assert bound["lo"] <= r["contrast"] <= bound["hi"]
    summary["polygon"] = dict(
        count=len(limits),
        checked=len(data["rays"]),
        max_relative_change=max(
            abs(r["contrast"] / r["rough"] - 1) for r in data["rays"]
        ),
        resolved=sum(r["resolved"] for r in limits.values()),
        below=sum(r["below"] for r in limits.values()),
    )
    return summary


def build_page(data):
    def outward(value, direction):
        # The worker exported binary floats of exact rational endpoints.
        # Pad by more than twice the binary conversion error before rounding.
        low = direction == ROUND_FLOOR
        v = Decimal.from_float(value) * Decimal(
            "0.999999999999999" if low else "1.000000000000001"
        )
        return str(
            v.quantize(Decimal(1).scaleb(v.adjusted() - 3), rounding=direction)
        ).lower()

    grid = [[None] * 125 for _ in range(61)]
    for row in data["limits"]:
        grid[row["n"] - 4][row["centiseconds"] - 1] = [
            outward(row["lo"], ROUND_FLOOR),
            outward(row["hi"], ROUND_CEILING),
            int(row["resolved"]) - int(row["below"]),
        ]
    checks = {
        str(r["n"]) + "-" + str(r["centiseconds"]): r["contrast"] for r in data["rays"]
    }
    page = (HERE / "inference.template.html").read_text()
    page = page.replace("__GRID__", json.dumps(grid, separators=(",", ":"))).replace(
        "__RAYS__", json.dumps(checks)
    )
    (OUTPUT / "inference.html").write_text(page)


def make_report():
    assert __debug__, "keep the checks enabled"
    data = read_workers()
    summary = crosscheck(data)
    build_page(data)
    summary["solar"], rows = solar.compare()
    with (OUTPUT / "solar.csv").open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0])
        writer.writeheader()
        writer.writerows(rows)
    summary["enclosure"] = {
        key: list(map(float, value)) for key, value in bounds.enclosure().items()
    }
    summary["target"] = experiment.target()
    summary["two_records"] = [
        experiment.match(h, *experiment.target()[:2]) for h in (0.25, 0.5)
    ]
    summary["cycle"] = [
        str(v) for v in field.balanced([1, 1], [(1, 0, 2), (2, 0, 1), (1, 2, 1)])[0]
    ]
    summary["verification_host"] = gethostname()
    files = [
        OUTPUT / (file + ".json")
        for file in ("brain-d1", "brain-d2", "joint", "trace", "rays", "limits")
    ]
    files += [solar.yb.HERE / f for f in ("ptb_ratio.csv", "earth_sun.csv")]
    files += sorted(HERE.glob("*.py"))
    summary["sha256"] = {path.name: digest(path) for path in files}
    (OUTPUT / "summary.json").write_text(
        json.dumps(summary, indent=2, allow_nan=False) + "\n"
    )
    print(
        json.dumps(
            {
                key: summary[key]
                for key in ("geometry", "response", "joint", "trace", "polygon")
            },
            indent=2,
        )
    )


if __name__ == "__main__":
    make_report()
