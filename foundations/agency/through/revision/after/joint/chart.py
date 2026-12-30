"""Two diagnostic plots for the full records."""
def plot(plane,cells):
    out=['<svg xmlns="http://www.w3.org/2000/svg" width="1060" height="450" viewBox="0 0 1060 450">',
         '<title>Two tests of a hidden mixture</title>',
         '<desc>The split score needs less visibility than the old score. At their own boundary the hidden devices match all ordinary probabilities, then diverge on a concealed spin reversal.</desc>',
         '<rect width="1060" height="450" fill="#fbfaf6"/>',
         '<g font-family="system-ui, sans-serif" fill="#142f3c">']
    def label(x,y,msg,n=15,bold=False,anchor="start"):
        out.append(f'<text x="{x}" y="{y}" text-anchor="{anchor}" font-size="{n}" font-weight="{650 if bold else 400}">{msg}</text>')
    def line(x,y,a,b,color="#d8dcd8",width=1):
        out.append(f'<path d="M{x} {y} L{a} {b}" fill="none" stroke="{color}" stroke-width="{width}"/>')
    color=["#485776","#bd5422","#00776b"]
    label(32,42,"How much visibility is enough?",24,True)
    label(32,70,"Lower curves tolerate more uniform loss.",16)
    label(573,42,"Can we tell the devices apart?",24,True)
    label(573,70,"Change in matched sign correlation at strength 0.821",16)
    rows=sorted((float(k),z) for p,row in plane["results"].items() if p!="tests" for k,z in row["data"].items())
    def x(a):
        return 88+(a-.7)*2000
    def y(a):
        return 110+180*(1-a)/.015
    for v in (1.,.995,.99,.985):
        line(88,y(v),514,y(v))
        label(78,y(v)+5,f"{100*v:.1f}%",13,False,"end")
    for a in (.70,.75,.80,.85,.90):
        label(x(a),315,f"{a:.2f}",14,False,"middle")
    label(298,341,"First measurement strength",15,False,"middle")
    for i,(tag,name) in enumerate(zip(("old","v","circle"),("Two scores, earlier bound","Split score, including a one-setting writer","Split score, two capped types alone"))):
        xy=" ".join(f"{x(a):.2f},{y(z[tag]):.2f}" for a,z in rows)
        out.append(f'<polyline points="{xy}" stroke="{color[i]}" fill="none" stroke-width="3"/>')
        line(60,364+25*i,97,364+25*i,color[i],3)
        label(106,369+25*i,name,15)
    line(545,24,545,424)
    signs=cells["audit"]["example"]
    for i,(mode,name) in enumerate(zip(("source","white","readout"),("Distant sign noise","Uniform background","Two noisy reports"))):
        yy=128+69*i
        label(575,yy,name,15,True)
        v=signs[mode]["flip"]
        line(588,yy+22,588+v*1380,yy+22,color[2],14)
        label(602+v*1380,yy+27,f"+{v:.4f}",16,True)
    label(575,343,"Ordinary difference",16,True)
    label(940,343,"0",16,True)
    label(575,370,"Bars show the hidden mixture minus the target",15)
    label(575,393,"after a secret spin reversal. Each pair starts at",15)
    label(575,416,"the two-type boundary with identical probabilities.",15)
    return "\n".join(out+["</g>","</svg>",""])
