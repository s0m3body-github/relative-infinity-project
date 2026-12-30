"""Plot the actual phase windows and the returned reversal bounds without plotting libraries."""
from pathlib import Path
import json

from .reverse import reverse_order, LENGTHS

HERE = Path(__file__).parent


def render():
    data = json.loads((HERE/"reverse.json").read_text())["audit"]["comparison"]
    items = ['<svg xmlns="http://www.w3.org/2000/svg" width="1100" height="652" viewBox="0 0 1100 652" role="img">',
             '<title>Opposite order of identical opportunities</title>',
             '<desc>Each colour denotes the one phase receiving each slot. A forward and a reversed clock have identical loads. The accuracy ceiling falls to chance on reversal.</desc>',
             '<rect width="1100" height="652" fill="#fbfcfe"/>',
             '<g font-family="DejaVu Sans, sans-serif">']
    ink, gray, blue, rust = "#192f48", "#475e72", "#005986", "#ad4518"
    colours = (blue, "#b94c1e", "#147a71", "#754f95")

    def label(x, y, msg, colour=ink, size=17, anchor="start", bold=400):
        items.append(f'<text x="{x}" y="{y}" text-anchor="{anchor}" font-size="{size}" '
                     f'font-weight="{bold}" fill="{colour}">{msg}</text>')

    def line(x1, y1, x2, y2, colour, width=1):
        items.append(f'<path d="M{x1} {y1}L{x2} {y2}" stroke="{colour}" stroke-width="{width}"/>')

    label(38, 40, "Same delivery opportunities, opposite order", size=26, bold=700)
    label(38, 72, "In this example each phase receives 216 of the 864 messages between the two readouts.", gray)
    slots = reverse_order(9, 12)
    for i, seq in enumerate((slots[::-1], slots)):
        y = 93+i*48
        label(38, y+21, ("Forward", "Reverse")[i], bold=700)
        for j in range(4):
            path = "".join(f"M{177+t} {y+7*j}v6" for t, slot in enumerate(seq) if slot == j)
            items.append(f'<path stroke="{colours[j]}" stroke-width="1" d="{path}"/>')
    label(177, 200, "First message", gray, 15)
    label(609, 200, "Each row is one possible phase", gray, 15, "middle")
    label(1041, 200, "Last message", gray, 15, "end")
    line(38, 222, 1062, 222, "#c7d2de")
    label(38, 257, "Chance of identifying the mechanism", size=22, bold=700)
    label(38, 284, "One fixed disposition or one device using its own feedback, with equal prior odds.", gray)
    for rate in range(50, 101, 10):
        y = 546-(rate-50)*4.6
        line(111, y, 1040, y, "#dbe3eb")
        label(95, y+5, f"{rate}%", gray, 16, "end")
    for j, n in enumerate(LENGTHS):
        row = data[f"12-{n}"]
        x = 196+149*j
        for offset, rate, colour in ((-27, row["forward"], blue), (27, row["upper_1e12"]/1e12, rust)):
            y = 546-(100*rate-50)*4.6
            items.append(f'<rect x="{x+offset-23}" y="{y:.4f}" width="46" height="{546-y:.4f}" fill="{colour}"/>')
            if offset < 0:
                value = f"{100*rate:.2f}" if rate < 0.99995 else f"{100*rate:.4f}"
            else:
                value = f"{((row['upper_1e12']+10**8-1)//10**8)/100:.2f}"
            label(x+offset, round(y)-6, value, colour, 13, "middle", 700)
        label(x, 570, row["probes"], ink, 17, "middle")
    label(574, 594, "Total probes per device", gray, 16, "middle")
    for x, colour, desc in ((75, blue, "Forward, achieved with one latch"), (566, rust, "Reverse, upper bound for any reader")):
        line(x, 623, x+29, 623, colour, 9)
        label(x+43, 629, desc, colour, 17, bold=700)
    items.append('</g></svg>')
    return '\n'.join(items)+'\n'


if __name__ == "__main__":
    print(render(), end="")
