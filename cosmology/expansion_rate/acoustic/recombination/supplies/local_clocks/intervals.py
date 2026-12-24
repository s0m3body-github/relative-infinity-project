"""Which clock offsets can be measured with an arbitrary reference phase at every date?"""

from collections import defaultdict
from fractions import Fraction as F
from itertools import pairwise

from .records import HERE, table


class Calibrations:
    def __init__(self, edges):
        self.groups = sorted({group for _, _, group in edges})
        index = {g: i for i, g in enumerate(self.groups)}
        network = defaultdict(list)
        for start, end, group in edges:
            if end <= start:
                raise ValueError("An evaluation needs a positive duration.")
            network[start].append((end, index[group]))
            network[end].append((start, index[group]))
        phases = {}
        self.components = 0
        self.pivots = {}
        for date in network:
            if date in phases:
                continue
            self.components += 1
            phases[date] = [0] * len(index)
            stack = [date]
            while stack:
                start = stack.pop()
                for end, column in network[start]:
                    if end in phases:
                        continue
                    phases[end] = phases[start].copy()
                    phases[end][column] += end - start
                    stack.append(end)
        self.dates = len(phases)
        self.cycles = len(edges) - self.dates + self.components
        for start, end, group in edges:
            row = [a - b for a, b in zip(phases[end], phases[start], strict=True)]
            row[index[group]] -= end - start
            if any(row):
                self.add(row)

    def reduce(self, row):
        for pivot, basis in sorted(self.pivots.items()):
            if row[pivot]:
                weight = row[pivot]
                row = [v - weight * c for v, c in zip(row, basis, strict=True)]
        return row

    def add(self, row):
        row = self.reduce(row)
        if any(row):
            pivot = next(i for i, v in enumerate(row) if v)
            self.pivots[pivot] = [F(v, row[pivot]) for v in row]

    def identifies_linear(self, coefficients):
        if coefficients.keys() - set(self.groups):
            raise ValueError("An instrument era is absent from the observations.")
        return not any(self.reduce([coefficients.get(g, 0) for g in self.groups]))

    def identifies(self, a, b):
        return a == b or self.identifies_linear({a: -1, b: 1})


def audit(rows):
    optical = [r for r in rows if int(r["optical"])]
    edges = [
        (int(r["start"]), int(r["end"]), (r["clock"], r["reference_year"]))
        for r in optical
    ]
    solve = Calibrations(edges)
    # Embed equal-window constraints in the same list of eras, including isolated eras.
    equal = Calibrations([])
    equal.groups = solve.groups.copy()
    by_window = defaultdict(list)
    for start, end, group in edges:
        by_window[start, end].append(group)
    for groups in by_window.values():
        for a, b in pairwise(groups):
            equal.add([int(g == a) - int(g == b) for g in equal.groups])
    eras = defaultdict(list)
    for clock, era in solve.groups:
        eras[clock].append(era)
    steps = {}
    for clock, sequence in eras.items():
        for early, late in pairwise(sequence):
            a, b = (clock, early), (clock, late)
            steps[f"{clock} {early}/{late}"] = {
                "equal_window": equal.identifies(a, b),
                "all_cycles": solve.identifies(a, b),
            }
    return {
        "evaluations": len(edges),
        "windows": len(by_window),
        "dates": solve.dates,
        "date_components": solve.components,
        "cycles": solve.cycles,
        "instrument_eras": len(solve.groups),
        "equal_window_rank": len(equal.pivots),
        "cycle_rank_for_offsets": len(solve.pivots),
        "steps": steps,
    }


def input_tables():
    earlier = table(HERE / "bipm-windows.csv") + table(HERE / "additional-optical.csv")
    extra = table(HERE / "remaining-windows.csv")
    rows = earlier + extra
    by_clock = defaultdict(list)
    for r in rows:
        by_clock[r["clock"]].append((int(r["start"]), int(r["end"])))
    if any(
        b > c for obs in by_clock.values() for (_, b), (c, _) in pairwise(sorted(obs))
    ):
        raise ValueError("An instrument contributed overlapping exposure intervals.")
    return earlier, extra


if __name__ == "__main__":
    import json

    earlier, extra = input_tables()
    print(json.dumps(audit(earlier + extra), indent=2))
