"""A quick comparison of the two decoys and the two proposed scores."""
def plot(probe,rounded):
    z=['<svg xmlns="http://www.w3.org/2000/svg" width="1120" height="468" viewBox="0 0 1120 468">',
       '<title>What the two decoys reproduce and how many launches the new test needs</title>',
       '<desc>The two decoys hide a reversal or reset. Exchanging axes reveals both. The preferred statistic depends on where noise occurs.</desc>',
       '<rect width="1120" height="468" rx="14" fill="#F6F7F4"/>',
       '<g font-family="system-ui, sans-serif" fill="#182D37">']
    def text(x,y,s,size=16,bold=400,anchor="start",color="#182D37"):
        z.append(f'<text x="{x}" y="{y}" text-anchor="{anchor}" font-size="{size}" font-weight="{bold}" fill="{color}">{s}</text>')
    def box(x,y,w,h,c):
        z.append(f'<rect x="{x}" y="{y}" width="{w}" height="{h}" rx="5" fill="{c}"/>')
    box(545,27,2,414,"#D6DEDC")
    text(32,48,"Can a spare spin hide the bypass?",24,650)
    text(32,80,"Largest absolute error in one outcome probability",16)
    text(32,107,"Strength 0.821, distant sign noise at the old boundary",14)
    for i,name in enumerate(("One probe","Bell probe")):
        text(313+132*i,148,name,15,600,"middle")
    for j,(op,name) in enumerate((("keep","No change"),("flip","Reverse both axes"),("reset","Replace by random spin"),
                                  ("Z","Reverse one axis"),("exchange","Exchange the axes"),("turn","Turn by 45°"))):
        y=177+j*40
        text(32,y+5,name)
        for i,k in enumerate(("spare","pair")):
            v=probe["example"]["source"][op][k]
            x=313+132*i
            box(x-62,y-16,124,32,"#D8EDE6" if v<1e-10 else "#F5DAC7")
            text(x,y+5,"Matches" if v<1e-10 else f"{v:.4f}",15,600,"middle")
    text(32,429,"A match covers all 64 entries to within 10⁻¹⁰.",15)
    text(580,48,"Forecast at 99% visibility",24,650)
    text(580,80,"Millions of launches across all three arms",16)
    text(580,107,"Five delivery links, each score chosen in advance",14)
    colors=["#126F63","#425A8B"]
    for i,title in enumerate(("Four terms","Three terms")):
        box(580+174*i,136,18,12,colors[i])
        text(607+174*i,148,title,15,600)
    for j,(k,title) in enumerate((("source","Distant sign noise"),("white","Uniform background"),("readout","Two noisy reports"))):
        y=188+j*80
        text(580,y,title,16,600)
        for i,name in enumerate(("match","plain")):
            n=rounded["results"][name]["costs"]["5"]["0.99"][k]
            w=n/1e6*12 if n else 0
            box(580,y+9+i*21,w,14,colors[i])
            text(588+w,y+21+i*21,f"{n/1e6:.2f}" if n else "No positive gap",14,550)
    text(580,429,"Neither score tolerates a 1% axis reversal here.",15)
    return "\n".join(z+["</g>","</svg>",""])
