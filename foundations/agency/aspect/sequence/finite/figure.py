"""Render the published finite counter comparison using the Python standard library."""
from pathlib import Path
import json

HERE = Path(__file__).parent


def render():
    table = json.loads((HERE/"cap.json").read_text())["audit"]["table"]
    rows = json.loads((HERE/"blind.json").read_text())["results"]["cent-32"]["data"]
    ink, gray = "#142D3B", "#486072"
    red, blue, teal = "#A73D15", "#16529B", "#006D63"
    out = ['<svg xmlns="http://www.w3.org/2000/svg" width="1060" height="502" viewBox="0 0 1060 502" role="img">',
           '<title>What makes feedback visible?</title>',
           '<desc>The same reader performs best at an intermediate cap with independent returns. '
           'A three-error trigger is hidden if the fault count cannot exceed two.</desc>',
           '<rect width="1060" height="502" fill="#F8FAFC"/>',
           '<g font-family="DejaVu Sans,sans-serif">']

    def label(x, y, msg, colour=ink, size=16, anchor="start", bold=400):
        out.append(f'<text x="{x}" y="{y}" text-anchor="{anchor}" font-size="{size}" '
                   f'font-weight="{bold}" fill="{colour}">{msg}</text>')

    def line(x, y, end, stop, colour, width=1):
        out.append(f'<path d="M{x} {y} L{end} {stop}" stroke="{colour}" stroke-width="{width}"/>')

    label(30, 37, "A   How much history should a device keep?", ink, 21, bold=700)
    label(30, 68, "Correct identification after 864 attempted writes", gray)
    line(566, 22, 566, 475, "#C1CED8")
    keys = [("reverse", "Reversed bursts", teal), ("iid", "Independent", blue),
            ("regular", "Regular", red)]
    for pos, (_, msg, col) in zip((32, 235, 400), keys):
        line(pos, 106, pos+19, 106, col, 4)
        label(pos+27, 111, msg, col, 15, bold=700)
    for j in range(6):
        y = 150+46*j
        line(86, y, 526, y, "#C9D5DE")
        label(76, y+5, str(100-10*j)+"%", gray, 15, "end")
    for k in range(1, 13):
        label(46+40*k, 405, k, gray, 15, "middle")
    for key, _, colour in keys:
        coords = []
        for k in range(1, 13):
            p = table[str(k)]["0"]["identification"][key]
            coords.append((46+40*k, round(150+460*(1-p), 3)))
        points = " ".join(f"{x},{y}" for x, y in coords)
        out.append(f'<polyline points="{points}" fill="none" stroke="{colour}" stroke-width="3"/>')
        for x, y in coords:
            out.append(f'<circle cx="{x}" cy="{y}" r="4" fill="{colour}"/>')
    label(306, 437, "Cap K on the signed count", ink, 17, "middle", 700)
    label(30, 474, "Every slot has a 25% chance of receiving the request.", gray, 15)
    label(590, 37, "B   Which errors occur together?", ink, 21, bold=700)
    label(590, 68, "A separate device switches after three mismatches.", gray)
    label(590, 111, "Reversals per million trials", ink, 17, bold=700)
    label(590, 151, "Return errors", gray, 15)
    label(897, 151, "No request", gray, 15, "end")
    label(1030, 151, "Requested", gray, 15, "end")
    line(590, 166, 1030, 166, "#C9D5DE")
    for y, msg, key in ((202, "Independent", "independent_"), (258, "At most two", "")):
        label(590, y, msg, ink, 17)
        for x, field in ((897, "passive"), (1030, "active")):
            label(x, y, f'{1e6*rows[key+field]:,.2f}', blue if x == 897 else ink, 17, "end", 700)
    line(590, 280, 1030, 280, "#C9D5DE")
    label(590, 322, "Both wires have the same probabilities", ink, 17, bold=700)
    label(590, 355, "One particular slot fails", gray)
    label(1030, 355, "1 in 100", teal, 17, "end", 700)
    label(590, 389, "Two particular slots both fail", gray)
    label(1030, 389, "1 in 10,000", teal, 17, "end", 700)
    label(590, 441, "32 return slots between two 25-report blocks.", gray, 15)
    label(590, 474, "Expected counts under the model.", gray, 15)
    out.append('</g></svg>')
    return "\n".join(out)+"\n"
