"""Rebuild the four SVG figures from the public records. Standard library only."""
import argparse
from html import escape
import json
from pathlib import Path
import re

HERE = Path(__file__).resolve().parent
INK, FG, DIM, GRID = "#081525", "#f7fbff", "#bccde1", "#34465d"
GOLD, SKY, MINT = "#ffb14d", "#73caff", "#7ee2c0"
COLORS = GOLD, SKY, MINT
TRIALS = "ABC"


class Drawing:
    def __init__(self, height, title):
        self.items = [f'<svg xmlns="http://www.w3.org/2000/svg" width="1040" height="{height}" '
                      f'viewBox="0 0 1040 {height}" font-family="DejaVu Sans, sans-serif">',
                      f"<title>{escape(title)}</title>",
                      f'<rect width="1040" height="{height}" rx="16" fill="{INK}"/>']

    def label(self, x, y, text, size=21, color=FG, anchor="start", bold=False):
        self.items.append(f'<text x="{x}" y="{y}" text-anchor="{anchor}" font-size="{size}" '
                          f'fill="{color}" font-weight="{700 if bold else 400}">{escape(str(text))}</text>')

    def line(self, x, y, u, v, color=GRID, width=2, dash="none"):
        self.items.append(f'<path d="M{x} {y} L{u} {v}" stroke="{color}" stroke-width="{width}" '
                          f'stroke-dasharray="{dash}" fill="none" stroke-linecap="round"/>')

    def marker(self, x, y, i, r=7):
        style = f'fill="{COLORS[i]}" stroke="{INK}" stroke-width="1.5"'
        if i == 0:
            s = f'circle cx="{x}" cy="{y}" r="{r}"'
        else:
            rot = 45 if i == 1 else 0
            s = (f'rect x="{x-r}" y="{y-r}" width="{2*r}" height="{2*r}" '
                 f'transform="rotate({rot} {x} {y})"')
        self.items.append(f'<{s} {style}/>')

    def legend(self, x, y):
        for i in range(3):
            self.marker(x+80*i, y-7, i, 8)
            self.label(x+80*i+17, y, TRIALS[i], 20, COLORS[i], bold=True)

    def finish(self):
        return "\n".join(self.items+["</svg>", ""])


def traces(data):
    g = Drawing(432, "Two probe velocities from time 6 to time 16")
    g.label(35, 44, "Velocity during contact and after exit", 26, bold=True)
    g.legend(772, 44)
    for probe in (0, 1):
        left = 84 + 500 * probe
        g.label(left, 91, f"Probe {173+probe}", 21, SKY, bold=True)
        for k in (0, 1, 2):
            y = 335 - 100*k
            g.line(left, y, left+405, y)
            g.label(left-14, y+6, f"{k*.4:.1f}", 17, DIM, "end")
        for t in (6, 8, 10, 12, 14, 16):
            x = left + (t-6)*40.5
            g.label(x, 367, t, 18, FG if t in (10, 14) else DIM, "middle", True)
            if t in (10, 14):
                g.line(x, 116, x, 337, DIM, 1.4, "4 6")
        for i in (2, 1, 0):
            coords = [(left+40.5*(t-6), round(335-250*data["traces"][i][t][probe], 3))
                      for t in range(6, 17)]
            for a,b in zip(coords, coords[1:]):
                g.line(*a, *b, COLORS[i], 2.4)
            for x,y in coords:
                g.marker(x, y, i, (4, 6, 8)[i])
    g.label(520, 407, "Time since contact   /   Markers show samples. Lines join successive readings.", 18, DIM, "middle")
    return g.finish()


def distances(data):
    g = Drawing(376, "Trial positions at time 14 differ despite matching velocities")
    g.label(36, 44, "Where the probes are at time 14", 26, bold=True)
    g.legend(772, 44)
    for j in (0, 1):
        left = 93 + j*500
        g.label(left, 89, f"Probe {173+j}", 22, bold=True)
        g.label(left, 119, f'Velocity in all three trials   {data["traces"][0][14][j]:.6f}', 18, DIM)
        for i,row in enumerate(data["positions"]):
            y = 167 + i*53
            x = round(left + 36*row[j], 3)
            g.label(left-24, y+7, TRIALS[i], 20, COLORS[i], "end", True)
            g.line(left, y, left+288, y, GRID, 4)
            g.line(left, y, x, y, COLORS[i], 3)
            g.marker(x, y, i, 9)
            g.label(left+404, y+7, f"{row[j]:.5f}", 20, COLORS[i], "end")
        for t in (0, 2, 4, 6, 8):
            g.label(left+36*t, 313, t, 17, DIM, "middle")
    g.label(520, 351, "Position in the laboratory, measured from the starting point", 19, DIM, "middle")
    return g.finish()


def timeline():
    g = Drawing(364, "Moving the export from after pickup to before pickup")
    g.label(36, 45, "Change just the time of export", 26, bold=True)
    g.label(1000, 44, "Event order   /   schematic", 17, DIM, "end")
    for row, labels in enumerate(((("Record", "near 10"), ("Collect", "16 to 32"), ("Export", "33 to 35")),
                                  (("Record", "near 10"), ("Export", "14 to 16"), ("Collect", "16 to 32")))):
        y = 136 + row*130
        g.label(36, y+6, ("Late export", "Early export")[row], 22, FG, bold=True)
        g.line(227, y, 977, y, GRID, 3)
        for k,(label,when) in enumerate((*labels, ("Read targets", "56 and 64"))):
            x = 278 + 212*k
            i = {"Record":1, "Collect":2, "Export":0}.get(label)
            c = FG if i is None else COLORS[i]
            if i is None:
                g.items.append(f'<circle cx="{x}" cy="{y}" r="8" fill="{FG}"/>')
            else:
                g.marker(x, y, i, 10)
            g.label(x, y-26, label, 21, c, "middle", True)
            g.label(x, y+39, when, 19, DIM, "middle")
    return g.finish()


def outcomes(data):
    g = Drawing(394, "Which targets move when the courier has access to a record?")
    g.label(34, 45, "What the two targets do", 26, bold=True)
    for x,title in [(269, "Required"), (555, "Late export"), (848, "Early export")]:
        g.label(x, 96, title, 21, DIM, "middle", True)
    for i in range(3):
        y = 146+76*i
        g.marker(46, y, i, 9)
        g.label(69, y+7, TRIALS[i], 22, COLORS[i], bold=True)
        for x, word in zip((269,555,848), [data["words"][i], *data["deliveries"][i]]):
            for j,bit in enumerate(word):
                cx = x-28+56*j
                fill = GOLD if bit == "1" else INK
                g.items.append(f'<circle cx="{cx}" cy="{y}" r="16" stroke="{GOLD}" stroke-width="2.5" fill="{fill}"/>')
            g.label(x+79, y+7, word, 19, FG, "middle")
        g.line(34, y+38, 1006, y+38, GRID, 1)
    g.label(520, 373, "Left to right   /   first and second targets      •      Filled moves, hollow stays at rest", 18, DIM, "middle")
    return g.finish()


def drawings():
    page = (HERE / "Keep-the-Signal.html").read_text(encoding="utf-8")
    data = json.loads(re.search(r'<script type="application/json" id="readings">(.*?)</script>', page, re.S)[1])
    return {"velocities.svg": traces(data), "positions.svg": distances(data),
            "timing.svg": timeline(), "targets.svg": outcomes(data)}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True)
    out = parser.parse_args().out
    out.mkdir(exist_ok=True, parents=True)
    for name, svg in drawings().items():
        (out/name).write_text(svg, encoding="utf-8")
