"""Draw the phase-14 offset curve with a second display of cross compatibility."""
from pathlib import Path
import json
from offsets import Profile
from strip import require

BASE = Path(__file__).parent


def draw():
    row = next(r for r in json.loads((BASE/"data/outgoing.json").read_text())["rows"] if r["j"]==14)
    profile = Profile(row["a"],row["h"],.02)
    data = [profile.measure(i/200) for i in range(321)]
    overlay = [m for m in data if m["half"]>0 and 2*m["half"]<=m["V"]]
    require(overlay and data[200] in overlay,"lag one")
    for d in overlay:
        require(abs(d["rate"]-d["separate"])<1e-10,"separate count")
    items = ['<svg xmlns="http://www.w3.org/2000/svg" width="1280" height="700" viewBox="0 0 1280 700">',
             '<title>Continuous moving receiver predictions for phase index 14</title>',
             '<desc>As offset grows, optimal cost rises from about 31 to 62 labels per natural log deadline. Around one unit sharing can still occur but no longer lowers the leading cost.</desc>',
             '<rect width="1280" height="700" fill="#080e18"/>',
             '<g font-family="DejaVu Sans, sans-serif">']
    ink,dim,blue,orange = "#f4f4f2","#afc2d7","#5ac6ff","#ff9c4a"
    def label(x,y,t,size=18,color=ink,anchor="start",weight=400):
        items.append(f'<text x="{x}" y="{y}" text-anchor="{anchor}" fill="{color}" font-size="{size}" font-weight="{weight}">{t}</text>')
    def line(x,y,r,t,color,width=1,dash=""):
        items.append(f'<path d="M{x} {y}L{r} {t}" stroke="{color}" stroke-width="{width}" fill="none" stroke-dasharray="{dash or "none"}"/>')
    def X(z):
        return 95+700*z
    def Y(v):
        return 510-9.2*(v-26)
    label(64,46,"RELATIVE INFINITY    /    HIDDEN PHASE                                     NUMERICAL FORECAST   ·   INDEX 14",16,blue,weight=700)
    label(62,100,"A shared prediction can stop saving labels",39,weight=700)
    label(65,145,"Labels per natural log of deadline",19,dim)
    for x,col,name in [(659,orange,"Optimal grouping"),(939,blue,"Separate directions")]:
        line(x,137,x+44,137,col,4,"9 6" if col==blue else "")
        label(x+55,144,name,19,col)
    left,right = X(overlay[0]["z"]),X(overlay[-1]["z"])
    items.append(f'<rect x="{left}" y="167" width="{right-left}" height="343" fill="#17344c"/>')
    for y in (30,40,50,60):
        line(95,Y(y),1215,Y(y),"#2b4157")
        label(78,Y(y)+6,str(y),18,dim,"end")
    for i in range(9):
        x = X(i/5)
        line(x,510,x,518,dim)
        label(x,543,f"{i/5:g}",18,dim,"middle")
    line(95,510,1215,510,dim)
    for k,color,dash in (("rate",orange,"none"),("separate",blue,"9 7")):
        points = " ".join(f'{X(d["z"]):.2f},{Y(d[k]):.2f}' for d in data)
        items.append(f'<polyline points="{points}" stroke="{color}" stroke-width="4" fill="none" stroke-dasharray="{dash}"/>')
    for i in (0,100,200):
        d = data[i]
        x,y = X(d["z"]),Y(d["rate"])
        items.append(f'<circle cx="{x}" cy="{y}" r="7" stroke="#080e18" stroke-width="3" fill="{orange}"/>')
        label(x-10 if i==100 else x+12,y+30 if i==200 else y-15,f'{d["rate"]:.2f}',19,orange,"end" if i==100 else "start",700)
    middle = (left+right)/2
    for j,t in enumerate(("Some pairs share","a prediction.","Separate coding","costs just as little.")):
        label(middle,315+27*j,t,18,ink,"middle",600)
    label(655,585,"Distance from the matched pulse centre  ·  model length units",20,ink,"middle")
    line(65,616,1215,616,"#2b4157")
    label(65,653,"Continuous histories   /   Radius 12   /   Error 1 percentage point   /   Exact receiver speed",18,dim)
    label(65,681,"The shaded range is numerical. The unit-offset argument assumes uniform scattering.",16,dim)
    items.append("</g></svg>")
    return "\n".join(items)+"\n",data


if __name__=="__main__":
    print(draw()[0],end="")
