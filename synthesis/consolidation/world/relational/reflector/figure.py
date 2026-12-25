"""Make a compact vector figure directly from the two returned records."""
import json
from .batch import HERE


def draw():
    counter = json.loads((HERE/"mirror-counter.json").read_bytes())["results"]
    flux = json.loads((HERE/"mirror-flux.json").read_bytes())["results"]
    ink,slate,teal,blue,rust = "#173045","#456074","#05665a","#2458a6","#b03c19"
    svg = ['<svg xmlns="http://www.w3.org/2000/svg" width="960" height="648" viewBox="0 0 960 648">',
           '<title>Clock ticks and the energy available to a moving receiver</title>',
           '<desc>The local counter finds zero, five, six, eight and eight ticks. The energy and clock product falls most at coupling 16.</desc>',
           '<rect width="960" height="648" fill="#fafcfb"/>',
           '<g font-family="DejaVu Sans, sans-serif">']

    def label(x,y,msg,size=14,color=slate,anchor="start",weight=400):
        svg.append(f'<text x="{x:.2f}" y="{y:.2f}" font-size="{size}" text-anchor="{anchor}" '
                   f'font-weight="{weight}" fill="{color}">{msg}</text>')

    def line(x,y,x2,y2,c="#cad6db",w=1):
        svg.append(f'<path d="M{x:.2f} {y:.2f} L{x2:.2f} {y2:.2f}" stroke="{c}" stroke-width="{w}"/>')

    label(32,36,"Which returns can the left oscillator count?",23,ink,weight=700)
    label(32,62,"Each mark is a local upcrossing. The counter sees no arrival schedule.   L = 512,   k = 0.01",15)
    for i,g in enumerate((0,.25,1,16,64)):
        y = 93+33*i
        row = counter[f"L512-g{g:g}"]["fine"]["events"]["primary"]
        label(108,y+5,f"g = {g:g}",15,ink,"end")
        line(132,y,828,y)
        for t in row["ticks"]:
            x = 132+t*696/38
            line(x,y-10,x,y+10,teal,4)
        label(853,y+5,f'{len(row["ticks"])} ticks',15,teal,weight=700)
    for i in (0,5,10,15,20,25,30,35,38):
        x = 132+i*696/38
        label(x,263,str(i),14,anchor="middle")
    label(480,286,"Elapsed left proper time / L",14,anchor="middle")
    line(32,307,928,307)
    label(32,342,"How closely does energy track the clock?",23,ink,weight=700)
    label(32,368,"Right incident rest energy × left interval, as a percentage of the ideal product 2Lk",15)
    for ratio in (80,85,90,95,100):
        y = 398+(100-ratio)*9
        label(108,y+5,str(ratio)+"%",14,anchor="end")
        line(132,y,796,y,slate if ratio==100 else "#cad6db")
    for j in range(8):
        label(132+j*94,601,str(j+1),14,anchor="middle")
    label(461,628,"Right encounter number",14,anchor="middle")
    for g,c in ((16,rust),(32,blue),(64,teal)):
        values = flux[f"e2-512-g{g}"]["fine"]["right"]
        last = None
        for j,h in enumerate(values):
            x = 132+j*94
            y = 398-900*h["product"]
            if last:
                line(x-94,last,x,y,c,2.4)
            svg.append(f'<circle cx="{x}" cy="{y:.2f}" r="3.5" fill="{c}"/>')
            last = y
        label(810,last+5,f'g {g}   {100*(1+values[-1]["product"]):.1f}%',14,c,weight=700)
    return "\n".join(svg+["</g>","</svg>"])+"\n"
