"""Verify the finite preparation witnesses and the two simultaneous windows."""
import json
from itertools import combinations
from math import atan, ceil, isclose, sin, sqrt, tan, tanh
from pathlib import Path

import spatial

DATA = Path(__file__).parent / "data"
SCALE = 1_000_000


def need(ok, problem):
    if not ok:
        raise ValueError(problem)


def distance(x, y):
    return max(abs(a - b) for a, b in zip(x, y, strict=True))


def witnesses(readings, record, delta):
    """The two strictness conventions differ at the compatibility threshold."""
    lower = record["packing"]
    cover = record["partition"]
    need(record["allowance"] == delta and 0 <= delta <= SCALE, "allowance")
    need(all(0 <= i < len(readings) for i in lower), "unknown preparation")
    for a, b in combinations(lower, 2):
        need(distance(readings[a], readings[b]) > 2*(SCALE+delta), ("packing", a, b))
    need(sorted(i for part in cover for i in part) == list(range(len(readings))), "coverage")
    for part in cover:
        need(part, "empty part")
        for column in zip(*(readings[i] for i in part), strict=True):
            need(max(column) - min(column) <= 2*(SCALE-delta), "incompatible part")
    counts = [len(lower), len(cover)]
    need(record["classes"] == counts, "label counts")
    need(record["bits"] == [(n-1).bit_length() for n in counts], "bit counts")


def reflect(mask):
    return ((mask & 0x55) << 1) | ((mask & 0xaa) >> 1)


def nine():
    data = json.loads((DATA / "nine.json").read_text())
    need(data["sites"] == [12, -12, 24, -24, 36, -36, 48, -48], "sites")
    need(data["times"] == [0, 2, 4, 8, 16, 32, 64, 100], "times")
    need(data["centres"] == [0, -24, 24] and data["scale"] == SCALE, "instrument")
    need(not data["flags"] and set(data["groups"]) == {"linear", "thirring"}, "controls")
    for law, result in data["groups"].items():
        y = result["micro_pp"]
        need(len(y) == 256 and all(len(row) == 8 for row in y), "masks or times")
        need(all(len(t) == 3 and all(type(v) is int for v in t)
                 for row in y for t in row), "integer triples")
        views = {
            "central100": [[row[-1][0]] for row in y],
            "central_history": [[t[0] for t in row] for row in y],
            "three_through32": [sum(row[:6], []) for row in y],
            "three_history": [sum(row, []) for row in y],
        }
        for d in range(1, 9):
            level = result["levels"][str(d)]
            need(set(level) == set(views), "view names")
            for name, rows in views.items():
                entry = level[name]
                witnesses(rows[:1 << d], entry["one"], 1)
                witnesses(rows[:1 << d], entry["sensitivity"], 1 + ceil(entry["step"] * SCALE))
        for i in range(256):
            for left, right in zip(y[i], y[reflect(i)], strict=True):
                need(distance(left, [right[0], right[2], right[1]]) <= 1, "reflection")
        pairs = [(i, reflect(i)) for i in range(256) if i < reflect(i)]
        need(len(pairs) == 120, "mirror count")
        for label in ("one", "sensitivity"):
            delta = result["levels"]["8"]["three_history"][label]["allowance"]
            separated = [(i, j) for i, j in pairs
                         if distance(views["three_history"][i], views["three_history"][j])
                         > 2*(SCALE+delta)]
            print(law, label, len(separated), "of 120 mirror pairs separated", separated[:1])
    print("Verified 128 finite packing and covering witnesses")


def windows():
    data = json.loads((DATA / "windows.json").read_text())
    need(data["windows"] == [[-12, 12], [4, 28]], "apertures")
    for n in ("16", "32", "64", "128"):
        m = data["grids"][n]["nonlinear"]
        y = [trace[21][0] for trace in m["trace"]]  # 63 + 21/8
        need(y == m["target"], "crossing sample")
        for i in range(2):
            diff = y[0][i] - y[1][i]
            need(isclose(diff, m["difference"][i], abs_tol=1e-10), "signed difference")
            need(isclose(abs(diff)/2, m["common_error"][i], abs_tol=1e-10), "midpoint")
        need(m["common_error"][0] < 1 < m["common_error"][1], "observer contrast")
        print("Mesh 1/" + n, "central and displaced gaps (pp)", m["difference"])
    forecasts = json.loads((DATA / "forecast.json").read_text())["groups"]
    for case, rows in data["profiles"].items():
        for r, prediction in zip(rows, forecasts[case]["all_roots"], strict=True):
            a, v = r["Q"]/4, r["velocity"]
            need(r["Q"] == prediction["Q"] and v == prediction["velocity"], "component")
            for radius in (24, 32):
                captured = 8*atan(tan(a/2)*tanh(radius*sin(a)/sqrt(1-v*v)))
                need(isclose(captured, r["Q"+str(radius)], abs_tol=1e-12), "profile")


if __name__ == "__main__":
    nine()
    windows()
    spatial.verify()
