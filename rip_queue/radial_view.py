"""A portable view of two measured bands as the assumed angular zero is varied."""

from simulator.job_budget import enter

if __name__ == "__main__":
    enter(exclusive=True)

import json, sys
import numpy as np
from . import radial_aperture as a

ROOT = a.ROOT
LIMITS = {40: (0.380, 0.464), 80: (0.00135, 0.00183)}


def grade(y, angle):
    lo, hi = LIMITS[angle]
    return lo <= y <= hi


def series(tag):
    doc, data = a.r.load(tag[0], int(tag[1]))
    t = doc["tests"][a.r.NAME]
    delta = np.arange(-200, 201) / 200.0
    s, p = a.points(data, np.cos(np.radians(40 + delta))).T
    q = a.points(data, np.cos(np.radians(80 + delta)))[:, 1]
    result = dict(forty=(s / p).tolist(), eighty=(q / t["absolute"]["value"]).tolist())
    for key, i in [("forty", 61), ("eighty", 100)]:
        if abs(t["prediction"][i] - result[key][200]) > 1.0e-10:
            raise ArithmeticError("Wrong central score")
    return result


def plot(v):
    pieces = [
        '<svg xmlns="http://www.w3.org/2000/svg" width="960" height="465" viewBox="0 0 960 465" style="width:100%;height:auto;font:15px system-ui,sans-serif;fill:#173047">',
        "<title>A common angular offset in the hydrogen detector at 54.4 eV</title>",
        '<rect width="960" height="465" fill="white"/>',
        '<text x="34" y="36" font-weight="700" font-size="21">Can the same angular offset bring both readings inside?</text>',
        '<text id="which" x="34" y="65">H4  ·  49 orbitals  ·  Frozen 52-event trial</text>',
    ]
    for k, (key, title, lo, hi, top, fac, ticks) in enumerate(
        [
            ("forty", "40°    2s / 2p", 0.38, 0.54, 0.464, 1, [0.38, 0.42, 0.50, 0.54]),
            (
                "eighty",
                "80°    Normalized 2p   (10⁻³ sr⁻¹)",
                1.55,
                1.95,
                1.83,
                1000,
                [1.55, 1.65, 1.75, 1.95],
            ),
        ]
    ):
        start = 88 + 458 * k

        def x(i):
            return start + 0.93 * i

        def y(q):
            return 359 - (q - lo) * 232 / (hi - lo)

        pieces.extend(
            [
                f'<text x="{start}" y="106" font-weight="600" font-size="17">{title}</text>',
                f'<rect x="{start}" y="{y(top)}" width="372" height="{359-y(top)}" fill="#e1f3ea"/>',
            ]
        )
        for val in ticks + [top]:
            color = "#227053" if val == top else "#d3dfe4"
            pieces.append(
                f'<path d="M{start} {y(val)}h372" stroke="{color}" stroke-width="1.25"/><text x="{start-11}" text-anchor="end" y="{y(val)+5}">{val}</text>'
            )
        for i in range(0, 401, 100):
            pieces.append(
                f'<text x="{x(i)}" y="385" text-anchor="middle">{(i-200)/200:g}°</text>'
            )
        pts = " ".join(f"{x(i):.2f},{y(z*fac):.3f}" for i, z in enumerate(v[key]))
        pieces.extend(
            [
                f'<polyline id="curve{k}" points="{pts}" fill="none" stroke="#1b537f" stroke-width="3"/>',
                f'<path id="bar{k}" d="M{x(200)} 127V359" stroke="#b65c21" stroke-dasharray="4 4" stroke-width="2"/>',
                f'<circle id="dot{k}" cx="{x(200)}" cy="{y(v[key][200]*fac)}" r="6" fill="#b65c21" stroke="white" stroke-width="2"/>',
            ]
        )
    pieces.extend(
        [
            '<text x="497" y="420" text-anchor="middle">Common change in the two scattering angles</text>',
            '<text x="497" y="448" text-anchor="middle" fill="#227053">Green shows the accepted part of each displayed range. The lower 80° limit is 1.35.</text></svg>',
        ]
    )
    return "\n".join(pieces)


HTML = """<!doctype html><html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>Hydrogen · A shared angular zero</title>
<style>body{background:#f5f7f8;color:#173047;font:16px/1.48 system-ui,sans-serif;margin:0}main{max-width:960px;margin:2em auto;padding:1.2em;background:white}select,button,input{font:inherit;accent-color:#1b537f}button,select{padding:.32em .62em;border:1px solid #afc0ca;border-radius:4px;background:white;color:#163f58}#controls,.values{display:flex;align-items:center;gap:12px;flex-wrap:wrap;margin:0 3%}input{flex:1;min-width:120px}.values div{flex:1;min-width:225px;padding:.8em;border-left:3px solid #227053;background:#e1f3ea}.values .miss{border-color:#b65c21;background:#fff0e5}p{margin:1em 3%}a{color:#16567d}output{min-width:74px;font-variant-numeric:tabular-nums}</style><main>
<div id="controls"><label>Target <select id="target">OPTIONS</select></label><label for="slider">Offset</label>
<input id="slider" type="range" min="-200" max="200" value="0" step="1"><output id="report"></output>
<button id="nominal">Reset</button><button id="shift">Try −0.25°</button></div>
GRAPHIC
<div class="values"><div id="res0"></div><div id="res1"></div></div>
<p>Moving the angular zero by −0.25° brings H4 inside the 40° band. The 80° count then rises above its limit. Try other targets at exactly the same probabilities. A and H use different radial bases. The suffix gives the number of g functions.</p>
<p>The slider changes both point settings together. The curves sample 0.005° steps. The <a href="../../repo/continuity/hydrogen-g-radial.md">study</a> separately tests a finite detector and possible weighting of rays. All data are local. Measurements come from <a href="../hydrogen-collision-response/williams1981.pdf#page=17">Williams, Table 2</a>.</p>
<script>
const data=SERIES;
const el=id=>document.getElementById(id);
function update(){
 const tag=el('target').value, i=Number(el('slider').value)+200, delta=(i-200)/200;
 el('report').textContent=(delta>0?'+':'')+delta.toFixed(3)+'°';
 el('which').textContent=tag+'  ·  '+((tag[0]==='H'?45:36)+Number(tag[1]))+' orbitals  ·  Frozen 52-event trial';
 ['forty','eighty'].forEach((key,k)=>{
  const raw=data[tag][key], val=raw[i]*(k?1000:1), low=k?1.55:.38, high=k?1.95:.54;
  const x=j=>88+458*k+.93*j, y=q=>359-((k?1000:1)*q-low)*232/(high-low);
  el('curve'+k).setAttribute('points',raw.map((v,j)=>x(j)+','+y(v)).join(' '));
  el('dot'+k).setAttribute('cx',x(i));el('dot'+k).setAttribute('cy',y(raw[i]));
  el('bar'+k).setAttribute('d','M'+x(i)+' 127V359');
  const inside=k?(val>=1.35&&val<=1.83):(val>=.38&&val<=.464),box=el('res'+k);
  box.className=inside?'':'miss';
  box.textContent=(k?'80°    ':'40°    ')+val.toFixed(6)+(k?' × 10⁻³ sr⁻¹':'')+'  ·  '+(inside?'Inside':'Outside');
 });
}
el('target').onchange=el('slider').oninput=update;
el('nominal').onclick=()=>{el('slider').value=0;update()};
el('shift').onclick=()=>{el('slider').value=-50;update()};
update();
</script></main></html>"""


def render(tags):
    data = {t: series(t) for t in tags}
    svg = plot(data["H4"])
    (ROOT / "angles.svg").write_text(svg)
    html = HTML.replace("OPTIONS", "".join(f"<option>{k}</option>" for k in tags))
    (ROOT / "angles.html").write_text(
        html.replace("GRAPHIC", svg).replace(
            "SERIES", json.dumps(data, allow_nan=False)
        )
    )


if __name__ == "__main__":
    render(sys.argv[1:] or ["H4", "H7", "H0", "A4", "A7", "A0"])
