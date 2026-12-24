"""Render four sample histories from the original mesh. No fitted parameters."""
import numpy as np
from returns import launch, load, BASE
import json


def draw():
    table = json.loads((BASE/"launch-forecast.json").read_bytes())["table"]
    rows = load("launch")
    y = np.array([rows[f"{i}-2"]["records"]["thirring"] for i in range(21)])
    p = launch.predictions(table["phases"])["full"]
    misses = np.argwhere(launch.edges(y,2)!=launch.edges(p,2)).tolist()
    ink,dim,blue,orange = "#f4f6fb","#b2c5da","#5ccaff","#ff9945"
    items = ['<svg xmlns="http://www.w3.org/2000/svg" width="1360" height="920" viewBox="0 0 1360 920">',
             '<title>Four missed predictions in 648 comparisons</title>',
             '<desc>Each panel shows the absolute difference in aperture readings around a peak. All four measured peaks cross two percentage points. The pulse prediction stays below. The fourth crossing changes with grid resolution.</desc>',
             '<rect width="1360" height="920" fill="#060d17"/>',
             '<g font-family="DejaVu Sans, sans-serif">']
    def text(x,y,t,size=18,color=ink,weight=400,anchor="start"):
        items.append(f'<text x="{x}" y="{y}" text-anchor="{anchor}" fill="{color}" font-size="{size}" font-weight="{weight}">{t}</text>')
    def line(x,y,r,t,color,width=1,dash="none"):
        items.append(f'<path d="M{x} {y}L{r} {t}" stroke="{color}" stroke-width="{width}" fill="none" stroke-dasharray="{dash}"/>')
    text(55,46,"RELATIVE INFINITY    /    HIDDEN PHASE      +      FINITE TIME",17,blue,700)
    text(1300,46,"max |Y₁ − Y₂| > 2ε",17,dim,400,"end")
    text(52,106,"The four crossings the pulse forecast missed",43,ink,700)
    text(55,154,"Absolute difference in percentage points",21,dim)
    for x,col,name in ((590,orange,"Field samples"),(830,blue,"Pulse forecast"),(1066,ink,"Decision limit")):
        line(x,147,x+41,147,col,3,"7 6" if col==ink else "none")
        text(x+55,154,name,19,col)
    for l,(i,r,w) in enumerate(misses):
        j = r+3
        X = 44+651*(l%2)
        Y = 186+320*(l//2)
        ds = [100*abs(a[i,:,w]-a[j,:,w]) for a in (y,p)]
        h = int(ds[0].argmax())
        items.append(f'<rect x="{X}" y="{Y}" width="620" height="300" rx="14" fill="#0f1d2e"/>')
        text(X+26,Y+40,f'{table["phases"][i]}   /   {table["phases"][j]}',21,ink,700)
        text(X+594,Y+40,f'z = {launch.OFFSETS[w]:g}',20,dim,400,"end")
        text(X+26,Y+72,f'Peak   {ds[0][h]:.5f} pp     ·     t = {launch.TIMES[h]}',17,orange,700)
        if l==3:
            text(X+594,Y+72,"Mesh sensitive",16,dim,400,"end")
        def xp(k):
            return X+330+18*(k-h)
        def yp(q):
            return Y+247-68*(q-.1)
        for val in (.0,1.,2.):
            line(xp(h-14),yp(val),xp(h+14),yp(val),ink if val==2 else "#36506b",1.3,"6 5" if val==2 else "none")
            text(xp(h-14)-14,yp(val)+5,f"{val:g}",15,dim,400,"end")
        for a,col in zip(ds[::-1],(blue,orange)):
            indices = range(h-14,h+15)
            pts = " ".join(f"{xp(k)},{yp(a[k]):.2f}" for k in indices)
            items.append(f'<polyline points="{pts}" stroke="{col}" stroke-width="2.6" fill="none"/>')
            if col==orange:
                for k in indices:
                    size = 5.3 if a[k]>.02*100 else 2.4
                    items.append(f'<circle cx="{xp(k)}" cy="{yp(a[k]):.2f}" r="{size}" fill="{col}"/>')
        for k in (h-14,h-7,h,h+7,h+14):
            text(xp(k),Y+282,str(launch.TIMES[k]),15,dim,400,"middle")
    text(55,861,"Laboratory time   ·   One sample every 16 units   ·   Dots above the limit mark incompatible readings",19,ink)
    text(55,897,"Panels show 29 samples around each field maximum. Connecting lines guide the eye. Each pair is named by its phase indices.",17,dim)
    return "\n".join(items+["</g></svg>"])


if __name__=="__main__":
    print(draw())
