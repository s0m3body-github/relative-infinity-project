"""Portable, offline comparisons of the calculated 3s percentages."""

from html import escape
import json
from .g_marks import ROOT


def svg(points, atom, fit, title):
    names = ["PECS", "CCC", "Background", "With return"]
    keys = ["PECS", "CCC", atom + "/background", atom + "/" + fit]
    colors = ["#555063", "#956a17", "#137c78", "#a83924"]
    out = [
        '<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 912 490" width="912" height="490" style="max-width:100%;height:auto;font-family:system-ui,sans-serif;font-size:14px;fill:#162841">',
        f"<title>{escape(title)}. Percentage of total 3s excitation by partial wave.</title>",
        '<rect width="100%" height="100%" fill="#fff"/>',
        f'<text x="30" y="33" font-size="21" font-weight="600">{escape(title)}</text>',
        '<text x="30" y="59" font-size="15">Share of integrated 3s excitation (%)  ·  54.4 eV  ·  Calculations only</text>',
    ]

    def X(j):
        return 65 + 53 * j

    def Y(v):
        return 425 - 8.5 * v

    out.append(
        f'<rect x="{X(3.5)}" y="{Y(35)}" width="{53*6}" height="{8.5*35}" fill="#f3f5ec"/>'
    )
    for v in range(0, 36, 5):
        out.append(
            f'<path d="M56 {Y(v)} H874" stroke="#d6e0e6"/><text x="43" y="{Y(v)+5}" text-anchor="end">{v}</text>'
        )
    for i in range(16):
        out.append(f'<text x="{X(i)}" y="447" text-anchor="middle">{i}</text>')
    out.append(
        '<text x="461" y="477" text-anchor="middle">Total orbital angular momentum J</text>'
    )
    for i, (name, key, color) in enumerate(zip(names, keys, colors, strict=True)):
        y = points[key]["percent"]
        x = 44 + i * 147
        path = " ".join(f"{X(j)},{Y(v):.3f}" for j, v in enumerate(y))
        dash = ["", 'stroke-dasharray="2 5"', 'stroke-dasharray="7 4"', ""][i]
        out.extend(
            [
                f'<path d="M{x} 93 h27" stroke="{color}" stroke-width="3" {dash}/>',
                f'<text x="{x+33}" y="98">{name}</text>',
                f'<polyline points="{path}" fill="none" stroke="{color}" stroke-width="{2 if i<3 else 3}" {dash}/>',
            ]
        )
        for j, v in enumerate(y):
            if i == 1:
                mark = f'rect x="{X(j)-4}" y="{Y(v)-4:.3f}" width="8" height="8"'
            else:
                mark = f'circle cx="{X(j)}" cy="{Y(v):.3f}" r="{4 if i==3 else 3}"'
            out.append(
                f'<{mark} fill="{"white" if i in (1,2) else color}" stroke="{color}"><title>{name} · J = {j} · {v:.3f}%</title></{mark.split()[0]}>'
            )
    out.append(
        '<rect x="689" y="86" width="24" height="12" fill="#f3f5ec"/><text x="720" y="98">J = 4–9</text></svg>'
    )
    return "".join(out)


def study():
    points = json.loads((ROOT / "partial.json").read_bytes())
    atoms = {
        "base-H": "H · 45 orbitals",
        "base-A": "A · 36 orbitals",
        "full-H": "H4 · 49 orbitals",
        "full-A": "A4 · 40 orbitals",
    }
    fits = {
        "extended": "1,886 checks",
        "joint": "1,846 checks",
        "full": "1,718 checks",
        "finite": "Finite subset",
        "pulse/0.02": "20 meV",
        "pulse/0.05": "50 meV",
        "pulse/0.25": "250 meV",
    }
    pages = []
    options = []
    for atom, label in atoms.items():
        if atom + "/background" not in points:
            continue
        for tag, name in fits.items():
            (fit,) = [
                k.split("/", 1)[1]
                for k in points
                if k.startswith(atom + "/" + tag + "/")
            ]
            caption = f"{label} · {name}"
            chart = svg(points, atom, fit, caption)
            if not pages:
                (ROOT / "partial.svg").write_text(chart)
            options.append(f'<option value="{len(pages)}">{caption}</option>')
            rows = []
            for key, short in [
                ("PECS", "PECS"),
                ("CCC", "CCC"),
                (atom + "/background", "Background"),
                (atom + "/" + fit, "With return"),
            ]:
                r = points[key]
                rows.append(
                    f'<tr><th>{short}</th><td>{r["first"]:.2f}%</td><td>{r["middle"]:.2f}%</td><td>{r["rest"]:.2f}%</td></tr>'
                )
            pages.append(
                "<section"
                + (" hidden" if pages else "")
                + ">"
                + chart
                + "<table><tr><th>Calculation</th><th>J = 0–3</th><th>J = 4–9</th><th>J ≥ 10</th></tr>"
                + "".join(rows)
                + "</table></section>"
            )
    (ROOT / "profiles.html").write_text(
        """<!doctype html><html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>Where the 3s yield moves</title>
<style>body{font:16px/1.5 system-ui;color:#162841;max-width:912px;margin:2em auto;padding:0 12px}select{font:inherit;padding:.45em;background:white;color:#162841;border:1px solid #657789;border-radius:.3em}table{border-collapse:collapse;width:100%;font-variant-numeric:tabular-nums}th,td{text-align:right;border-bottom:1px solid #cad6db;padding:.4em}th:first-child{text-align:left}tr:last-child{color:#a83924}a{color:#046864}</style>
<h1>Where the 3s yield moves</h1>
<label>Target and distribution <select onchange="document.querySelectorAll('section').forEach((el,i)=>el.hidden=i!==this.selectedIndex)">"""
        + "".join(options)
        + """</select></label>"""
        + "".join(pages)
        + """
<p>Each point is a percentage of the total on that calculation. The chart ends at J = 15. The last table column includes the remainder above 15. A common absolute multiplier cancels from these fractions. Hover over points for their values.</p>
<p>The two published profiles come from <a href="https://doi.org/10.1088/0953-4075/39/3/023">Williams et al. (2006), Figure 6</a>. Their L is the total orbital angular momentum J used here. Partial waves are theory comparisons. The experimental checks use photon and electron counts.</p></html>"""
    )


if __name__ == "__main__":
    study()
