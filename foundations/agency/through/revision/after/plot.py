"""Draw the feasible two-score plane using the archived optical readings."""
from math import sqrt


def chart(rows,a):
    def xy(x,y):
        return f"{88+960*(x-1.95):.2f},{506-850*(y-1.95):.2f}"
    x2,y2=a["late_cap_first"],a["early_cap_second"]
    p=xy(2.,y2)
    q=xy(x2,2.)
    frontier=" ".join(xy(x,sqrt(2)*(1+sqrt(1-x*x/8))) for x in
                      (2+(x2-2)*j/150 for j in range(151)))
    out=['<svg xmlns="http://www.w3.org/2000/svg" width="1030" height="590" viewBox="0 0 1030 590">',
         '<title>Two average Bell scores can be high for different reasons</title>',
         '<desc>Seven reported pairs fall below the line joining two devices. Each device exceeds two at only one stage. The proposed ideal instrument is above that line.</desc>',
         '<rect width="1030" height="590" fill="#fcfcfa"/>',
         '<g font-family="DejaVu Sans, sans-serif" fill="#193246" font-size="15">',
         '<text x="44" y="41" font-size="24" font-weight="bold">Can the two high scores come from different preparations?</text>',
         '<text x="88" y="83" font-weight="bold">Second score</text>',
         f'<polygon points="{xy(2,2)} {p} {q}" fill="#e1e9ef"/>',
         f'<polygon points="{frontier}" fill="#c6eee1"/>']
    for i in range(7):
        x=136+96*i
        out.extend([f'<path d="M{x} 102V506" stroke="#cdd4d8"/>',
                    f'<text x="{x}" y="530" text-anchor="middle">{2+i/10:.1f}</text>'])
    for j in range(5):
        y=463.5-j*85
        out.extend([f'<path d="M88 {y}H732" stroke="#cdd4d8"/>',
                    f'<text x="76" y="{y+5}" text-anchor="end">{2+j/10:.1f}</text>'])
    out.extend([f'<polyline points="{frontier}" fill="none" stroke="#007b69" stroke-width="2.8"/>',
                f'<path d="M{p} L{q}" stroke="#305876" stroke-width="2.8"/>',
                '<text x="414" y="562" font-weight="bold" text-anchor="middle">First score</text>'])
    for data in rows:
        x,y=data["observed"]
        u,v=data["error"]
        s,t=xy(x,y).split(",")
        out.append(f'<g transform="translate({s} {t})"><title>{data["id"]}</title>'
                   f'<path d="M{-960*u} 0H{960*u} M0 {-850*v}V{850*v}" stroke="#9b4500" stroke-width="1.8"/>'
                   '<circle r="5" fill="#c95b10" stroke="white" stroke-width="1.3"/></g>')
    for point in (p,q):
        out.append(f'<g transform="translate({point.replace(",", " ")})"><circle r="5" fill="#305876"/></g>')
    s,t=xy(a["first"],a["second"]).split(",")
    out.append(f'<g transform="translate({s} {t})"><path d="M0 -9L9 0L0 9L-9 0Z" fill="#005a48" stroke="white" stroke-width="1.2"/></g>')
    for j,(color,title,line1,line2) in enumerate((
        ("#007b69","Quantum limit","Independent requests","with a sealed first answer"),
        ("#005a48","Ideal proposal","Both scores on the same","prepared instrument"),
        ("#305876","Mixture limit","Each component exceeds","two at just one stage"),
        ("#ad4d0b","Photon experiments","Seven printed means with","one quoted error per axis"))):
        y=137+98*j
        out.extend([f'<g transform="translate(762 {y})" fill="{color}">',
                    ('<path d="M0 -6H30" stroke-width="3" stroke="currentColor" color="'+color+'"/>' if j in (0,2)
                     else '<path d="M15 -15L24 -6L15 3L6 -6Z"/>' if j==1 else '<circle cx="15" cy="-6" r="5"/>'),
                    f'<text x="43" y="0" font-weight="bold">{title}</text>',
                    f'<text y="25" fill="#364b5c">{line1}</text><text y="45" fill="#364b5c">{line2}</text></g>'])
    out.append('</g></svg>')
    return "\n".join(out)+"\n"
