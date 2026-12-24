"""Produce all six vector illustrations offline. No graphics library required."""
import json
from math import asin, cos, cosh, log, pi, sin, sqrt
from html import escape
from pathlib import Path
from verify import B, K, match, density

ink, grey, grid, bg = "#10253d", "#425c70", "#cedae1", "#f7f9fa"
amber, blue, teal = "#b54708","#0067b9","#007666"
home = Path(__file__).resolve().parent


class Plate:
    def __init__(self,num,title,note):
        self.items = [
            '<svg xmlns="http://www.w3.org/2000/svg" width="1120" height="488" viewBox="0 0 1120 488" role="img">',
            f'<title>{escape(title)}</title><desc>{escape(note)}</desc>',
            f'<rect width="1120" height="488" rx="14" fill="{bg}"/>',
            '<g font-family="DejaVu Sans, sans-serif">']
        self.text(38,52,num,amber,24,bold=True)
        self.text(103,53,title,ink,30,bold=True)
        self.line(38,74,1082,74)
        self.text(38,461,note,grey,19)

    def text(self,x,y,label,col=grey,size=19,anchor="start",bold=False):
        self.items.append(f'<text x="{x:.2f}" y="{y:.2f}" text-anchor="{anchor}" font-size="{size}" '
                          f'font-weight="{700 if bold else 400}" fill="{col}">{escape(str(label))}</text>')

    def line(self,x,y,X,Y,col=grid,width=1.5,dash="none"):
        self.items.append(f'<line x1="{x:.2f}" y1="{y:.2f}" x2="{X:.2f}" y2="{Y:.2f}" stroke="{col}" '
                          f'stroke-width="{width}" stroke-dasharray="{dash}"/>')

    def dot(self,x,y,col,r=6,fill=None):
        self.items.append(f'<circle cx="{x:.2f}" cy="{y:.2f}" r="{r}" fill="{fill or col}" stroke="{col}" stroke-width="2.5"/>')

    def path(self,pts,col,dash="none",width=4):
        a = " ".join(f"{x:.2f},{y:.2f}" for x,y in pts)
        self.items.append(f'<polyline points="{a}" stroke="{col}" stroke-width="{width}" fill="none" stroke-dasharray="{dash}" stroke-linejoin="round"/>')

    def result(self):
        return "\n".join(self.items+["</g></svg>\n"])


def series(lo,hi,n=280):
    return [lo+(hi-lo)*i/n for i in range(n+1)]


def anatomy():
    p = Plate("01","The envelope stays put while the phase turns",
              "Charge density across space at a = 0.60. Each hand shows the centre phase of u + v.")
    for i,phase in enumerate((0,pi/2,pi,3*pi/2)):
        x = 155+i*270
        p.text(x,117,("Start","¼ cycle","½ cycle","¾ cycle")[i],ink,22,"middle",True)
        p.dot(x,191,grid,46,bg)
        for t in (0,pi/2,pi,3*pi/2):
            p.line(x+39*cos(t),191+39*sin(t),x+46*cos(t),191+46*sin(t),grey,2)
        p.line(x,191,x+35*cos(phase),191+35*sin(phase),blue,4)
        p.dot(x+35*cos(phase),191+35*sin(phase),blue,4)
        p.dot(x,191,ink,3)
        p.line(x-115,374,x+115,374,grey)
        p.line(x,265,x,374,grid,2,"4 4")
        p.path([(x+18*u,374-138*density(.6,u)) for u in series(-6,6)],amber)
        for j in (-6,0,6):
            p.text(x+18*j,404,str(j).replace("-","−"),grey,17,"middle")
    return p.result()


def field():
    p = Plate("02","Two widths under the same changing field",
              "Example field σ/A = cos(0.7x) at its crest. The profiles are divided by their own central heights.")
    x = lambda u:560+73*u
    y = lambda w:271-125*w
    for v in (-1,0,1):
        p.line(110,y(v),1010,y(v),grid)
        p.text(92,y(v)+7,f"{v:g}",grey,18,"end")
    for j in range(-6,7,2):
        p.text(x(j),424,str(j).replace("-","−"),grey,17,"middle")
    p.text(1042,278,"x",ink)
    p.path([(x(u),y(cos(.7*u))) for u in series(-pi/1.4,pi/1.4)],teal,"3 5",3)
    for sign in (-1,1):
        p.path([(x(sign*u),y(cos(.7*u))) for u in series(pi/1.4,6)],teal,"3 5",3)
    for a,col,style in ((.6,amber,"none"),(.85,blue,"10 5")):
        p.path([(x(u),y(density(a,u)/density(a,0))) for u in series(-6,6)],col,style)
    for xx,col,title in ((135,amber,"A  ·  0.60"),(444,blue,"B  ·  0.85"),(764,teal,"External field")):
        p.line(xx,111,xx+40,111,col,4, "none" if col==amber else "10 5" if col==blue else "3 5")
        p.text(xx+55,118,title,col,20,bold=True)
    return p.result()


def slowdown(d):
    p = Plate("03","The largest departure changes sign",
              "Signed clock error in parts per million. The mapped interval follows cycle 14 of the original run.")
    x = lambda i:122+121*i
    y = lambda u:329-u*.176
    for v in (-250,0,250,500,750,1000):
        p.line(109,y(v),872,y(v),grey if v==0 else grid)
        p.text(91,y(v)+6,str(v).replace("-","−"),grey,18,"end")
    for i,row in enumerate(d["slowdown"]):
        p.text(x(i),410,f"{row[0]}×",ink,18,"middle")
    for j,col,label,style in ((1,grey,"Forecast","10 6"),(4,teal,"Same interval","2 6"),(2,amber,"Signed peak","none")):
        pts = [(x(i),y(row[j])) for i,row in enumerate(d["slowdown"])]
        p.path(pts,col,style)
        for a,b in pts:
            p.dot(a,b,col,5,bg if j!=2 else col)
        yy = pts[-1][1]+{1:8,2:14,4:-8}[j]
        p.text(881,yy,label,col,18,bold=True)
    p.text(109,115,"ppm",grey,18)
    p.text(820,120,"Time stretch only",grey,18)
    return p.result()


def staircase(d):
    p = Plate("04","Halve the drive scale. How much less disagreement?",
              "The staircase gives the leading factors. The last column uses separate pairs of archived readings.")
    p.text(40,117,"Preparation and drive",grey,19)
    p.text(435,117,"Leading factor",grey,19)
    p.text(1078,117,"Computed ratio",grey,19,"end")
    labels = ["Ordinary  ·  temporal","Matched  ·  temporal","Matched  ·  selected ν/k","Include the k² correction","Include the k⁴ correction"]
    for i,(l,(x,y)) in enumerate(zip(labels,d["steps"])):
        yy = 160+i*59
        p.text(40,yy+7,l,ink,21)
        col = amber if i==0 else blue
        for z in range(i+1):
            p.items.append(f'<rect x="{435+69*z}" y="{yy-15}" width="63" height="30" fill="{col}" rx="4"/>')
        p.text(445+69*(i+1),yy+8,f"{4**(i+1):,}×",col,21,bold=True)
        p.text(1075,yy+8,f"{float(x)/float(y):,.3f}×",ink,22,"end",True)
    p.text(436,431,"Each block multiplies the factor by four.",grey,17)
    return p.result()


def slopes():
    p = Plate("05","Equal slopes, different responses",
              "Same two objects on both plots. Left, the tangents are parallel. Right, dividing by E gives different B.")
    for i,(title,fun) in enumerate([("EB = I₂ / 2",lambda a:4*sin(a)*B(a)),("B = I₂ / (2E)",B)]):
        ox = 87+549*i
        x = lambda e:ox+(e-1.9)*204
        y = lambda f:379-f*(68 if i==0 else 139)
        p.text(ox,117,title,ink,22,bold=True)
        for f in ((0,1,2,3) if i==0 else (0,.5,1,1.5)):
            p.text(ox-14,y(f)+6,f"{f:g}",grey,17,"end")
            p.line(ox,y(f),ox+426,y(f))
        for e in (2,2.5,3,3.5,4):
            p.text(x(e),410,f"{e:g}",grey,17,"middle")
        p.text(ox+440,410,"E",ink)
        p.path([(x(4*sin(a)),y(fun(a))) for a in series(.51,1.54)],ink)
        for a,col,label in ((.60,amber,"A"),(match(),blue,"C")):
            e,f = 4*sin(a),fun(a)
            if i==0:
                p.path([(x(e+t),y(f+t*K(a))) for t in (-.37,.19)],col,"7 4",5)
            else:
                p.line(ox,y(f),x(e),y(f),col,2,"6 4")
            p.dot(x(e),y(f),col,7,bg)
            p.text(x(e)+14 if i==0 or label=="A" else x(e)-10,y(f)-(51 if i==1 and label=="C" else 15),
                   label if i==0 else f"{label}   {f:.3f}",col,20,
                   "start" if i==0 or label=="A" else "end",True)
    return p.result()


def common(d):
    p = Plate("06","A local difference shrinks. The long echo still grows.",
              "The prescribed field and the signal path stretch together. Each clock uses the same detector length.")
    for i,title in enumerate(("Clock RMS  ·  ppm","Radar growth  ·  %")):
        x = lambda j:157+116*j+536*i
        y = (lambda v:372-238*v/.5) if i==0 else (lambda v:372-238*v/2.5)
        p.text(x(0)-37,116,title,ink,21,bold=True)
        for v in ((0,.1,.2,.3,.4) if not i else (0,.5,1,1.5,2)):
            p.text(x(0)-56,y(v)+7,f"{v:g}",grey,17,"end")
            p.line(x(0)-42,y(v),x(3)+40,y(v))
        for j,s in enumerate(("16","32","64","128")):
            r = d["replay"]["B"+s]
            v = r["rms"] if not i else 100*r["growth"]
            col = amber if i==0 else blue
            p.items.append(f'<rect x="{x(j)-27}" y="{y(v):.3f}" width="54" height="{372-y(v):.3f}" fill="{col}" rx="1"/>')
            p.text(x(j),y(v)-10,f"{v:.4f}",col,17,"middle",True)
            p.text(x(j),405,s+"×",grey,18,"middle")
    return p.result()


def draw(d):
    return dict(anatomy=anatomy(), field=field(), slowdown=slowdown(d),
                staircase=staircase(d), slopes=slopes(), common=common(d))


if __name__=="__main__":
    for key,svg in draw(json.loads((home/"readings.json").read_bytes())).items():
        (home/(key+".svg")).write_text(svg,encoding="utf-8")
