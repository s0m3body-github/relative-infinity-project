"""Reproduce the two published tables and the layered lunar forward-model curve."""

import argparse
import csv
from html.parser import HTMLParser
from pathlib import Path
import re

DATA = Path(__file__).with_name("data")


class Table(HTMLParser):
    def __init__(self):
        super().__init__()
        self.rows = []
        self.row = None
        self.cell = None

    def handle_starttag(self, tag, attrs):
        if tag == "tr":
            self.row = []
        if tag in ("td", "th") and self.row is not None:
            self.cell = []

    def handle_data(self, data):
        if self.cell is not None:
            self.cell.append(data)

    def handle_endtag(self, tag):
        if tag in ("td", "th") and self.cell is not None:
            self.row.append(" ".join("".join(self.cell).split()))
            self.cell = None
        if tag == "tr" and self.row is not None:
            self.rows.append(self.row)
            self.row = None


def table(path):
    t = Table()
    t.feed(path.read_text())
    return t.rows


def write_csv(path, columns, rows):
    with path.open("w", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(columns)
        writer.writerows(rows)


def extract(raw, out):
    out.mkdir(parents=True, exist_ok=True)
    samples = []
    for row in table(raw / "drops-table.html"):
        if row and row[0].isdigit():
            samples.append(
                row[:3] + [x.strip() for cell in row[3:6] for x in cell.split("±")]
            )
    if len(samples) != 6 or any(len(row) != 9 for row in samples):
        raise ValueError("Droplet table format changed")
    write_csv(
        out / "drop_modes.csv",
        ["sample", "material", "mass_mg", "f2", "step2", "f3", "step3", "f4", "step4"],
        samples,
    )
    lunar = []
    case = None
    for row in table(raw / "park-table.html"):
        if row and row[0].startswith("Case "):
            case = row.pop(0).split()[-1]
        if len(row) >= 3 and re.fullmatch(r"k\d+", row[0].replace(" ", "")):
            lunar.append((case, row[0].replace(" ", ""), row[1], row[2]))
    if len(lunar) != 11:
        raise ValueError("Unexpected number of lunar solutions")
    write_csv(
        out / "grail_love.csv", ["case", "parameter", "value", "error_15x"], lunar
    )
    import pymupdf

    with pymupdf.open(raw / "park.pdf") as pdf:
        drawings = pdf[1].get_drawings()
    ticks = sorted(
        d["rect"].y0
        for d in drawings
        if d["fill"] is None
        and 142 < d["rect"].x0 < 143
        and 2 < d["rect"].width < 3
        and d["rect"].height < 0.01
        and 510 < d["rect"].y0 < 650
    )
    if len(ticks) != 6:
        raise ValueError("Expected six vertical axis ticks in Figure 1a")
    scale = 0.025 / (ticks[-1] - ticks[0])
    series = {}
    for name, color in [
        ("spherical", (0.9, 0.62, 0)),
        ("one_percent", (0, 0.62, 0.45)),
        ("observed_plot", (0, 0.45, 0.7)),
    ]:
        bars = sorted(
            (d["rect"].x0, (ticks[-1] - d["rect"].y0) * scale)
            for d in drawings
            if d["fill"]
            and tuple(round(x, 2) for x in d["fill"]) == color
            and abs(d["rect"].y1 - ticks[-1]) < 0.02
        )
        if len(bars) != 7:
            raise ValueError("Missing or repeated Figure 1a bars")
        series[name] = [f"{height:.8f}" for x, height in bars]
    write_csv(
        out / "grail_figure1.csv",
        ["parameter", *series],
        zip(["k20", "k21", "k22", "k30", "k31", "k32", "k33"], *series.values()),
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--raw", required=True, type=Path)
    p.add_argument("--out", required=True, type=Path)
    opt = p.parse_args()
    extract(opt.raw, opt.out)
