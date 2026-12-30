"""Draw the training study directly from its archived probabilities."""
from math import log2


def render(rows):
    ink, gray = "#122e3d", "#465d70"
    teal, blue, rust = "#00685f", "#235794", "#b14a16"
    light = "#dbe6ed"
    out = ['<svg xmlns="http://www.w3.org/2000/svg" width="1090" height="463" viewBox="0 0 1090 463" role="img">',
           '<title>What survives a change of wiring?</title>',
           '<desc>After 32 tests per position with two confirmations, a controller reverses 99.24 percent '
           'of the time with stable wiring and 10.27 percent after shuffling its flags. Continuing training '
           'eventually harms both fixed thresholds.</desc>',
           '<rect width="1090" height="463" fill="#f8fafc"/>',
           '<g font-family="DejaVu Sans,sans-serif">']

    def label(x, y, msg, colour=ink, size=16, anchor="start", bold=400):
        out.append(f'<text x="{x}" y="{y}" text-anchor="{anchor}" font-size="{size}" '
                   f'font-weight="{bold}" fill="{colour}">{msg}</text>')

    def line(x, y, end, stop, colour=light, width=1):
        out.append(f'<path d="M{x} {y} L{end} {stop}" stroke="{colour}" stroke-width="{width}"/>')

    label(26, 37, "A   Where did the requests land?", size=21, bold=700)
    label(26, 68, "Public reversal after 32 tests per position", gray)
    label(26, 90, "Two confirmations required", gray)
    line(520, 20, 520, 437)
    bars = [("stable", "Same wiring", teal), ("replaced", "Shuffle flags or replace wiring at test", rust),
            ("renewed", "New wiring every epoch", blue), ("erased", "Erase all flags", gray)]
    for i, (key, name, colour) in enumerate(bars):
        y = 132+68*i
        v = rows["2-32"][key]
        label(26, y, name)
        label(491, y, f"{100*v:.2f}%" if v > .001 else f"{100*v:.6f}%", colour, 16, "end", 700)
        line(26, y+20, 491, y+20, light, 14)
        line(26, y+20, round(26+465*v, 4), y+20, colour, 14)
    label(26, 404, "Shuffling preserves every flag count.", gray)
    label(26, 428, "Only the locations change.", gray)

    label(548, 37, "B   Can more tests hurt?", size=21, bold=700)
    label(548, 68, "Stable wiring, expanded probability scale", gray)
    for x, name, colour in [(550, "One confirmation", rust), (779, "Two confirmations", teal)]:
        line(x, 97, x+24, 97, colour, 4)
        label(x+33, 102, name, colour)
    for val in range(92, 101, 2):
        y = 364-(val-92)*28
        label(603, y+5, f"{val}%", gray, 15, "end")
        line(613, y, 1053, y)
    for j in range(0, 9, 2):
        x = 613+55*j
        label(x, 389, str(16 << j), gray, 15, "middle")
    for h, colour in [(1, rust), (2, teal)]:
        points = []
        for d in sorted(int(k.split("-")[1]) for k in rows if k.startswith(f"{h}-")):
            if d >= 16:
                v = rows[f"{h}-{d}"]["stable"]
                x, y = 613+55*log2(d/16), 364-28*(100*v-92)
                points.append(f"{x:.2f},{y:.2f}")
                out.append(f'<circle cx="{x:.2f}" cy="{y:.2f}" r="3.6" fill="{colour}"/>')
        coords = " ".join(points)
        out.append(f'<polyline points="{coords}" fill="none" stroke="{colour}" stroke-width="2.6"/>')
    label(825, 428, "Tests per position (log scale)", gray, 16, "middle")
    return "\n".join(out+["</g></svg>", ""])
