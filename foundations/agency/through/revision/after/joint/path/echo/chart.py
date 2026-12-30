"""Two consequences of the same hypothetical mean return."""
def plot(field,phase,cert):
    ink="#182F42"
    teal="#006D68"
    blue="#365680"
    rust="#924720"
    z=['<svg xmlns="http://www.w3.org/2000/svg" width="1160" height="510" viewBox="0 0 1160 510">',
       '<title>What a shared phase reveals and when extra switches help</title>',
       '<desc>Two returns can reveal their relative signs. With a phase reference, three stages give the lowest budget for the specified four-term test.</desc>',
       '<rect width="1160" height="510" rx="14" fill="#F6F8F7"/>',
       '<g font-family="system-ui, sans-serif">']
    def text(x,y,label,size=16,bold=400,align="start",color=ink):
        z.append(f'<text x="{x}" y="{y}" text-anchor="{align}" font-size="{size}" fill="{color}" font-weight="{bold}">{label}</text>')
    def box(x,y,w,h,c):
        z.append(f'<rect x="{x}" y="{y}" width="{w}" height="{h}" rx="4" fill="{c}"/>')
    text(32,42,"One weak return from each switch",26,700)
    text(32,72,"Conditional optical model with 0.01 mean photons per return and fresh independent operations",17)
    box(32,92,1096,2,"#D3DFDF")
    box(568,117,2,361,"#D3DFDF")
    text(32,137,"Can the exchange be read?",22,650)
    text(32,166,"Trace distance D in percent. Success is (1 + D) / 2.")
    for x,label in [(65,"Stages"),(194,"Unseen"),(327,"Faint"),(469,"Ideal")]:
        text(x,218,label,16,650,"middle")
    for n in range(1,5):
        row=phase["example"]
        values=[row[f"{n}/0.0"][0],row[f"{n}/0.01"][0],field["paths"]["0.01"][n-1]["distance"]]
        y=248+42*(n-1)
        text(65,y+5,n,17,600,"middle")
        for i,(x,v) in enumerate(zip((194,327,469),values)):
            box(x-56,y-18,112,33,("#E1EEEA","#E3EAF2","#D8E6ED")[i])
            text(x,y+5,("0" if not v else f"{100*v:.3f}")+"%",16,600,"middle")
    text(32,430,"All pulses share one unknown phase. The reader has",15)
    text(32,452,"no reference, a 0.01-photon reference or an ideal one.",15)
    text(32,474,"With separate hidden phases all entries would be zero.",15)
    text(598,137,"When does a longer route help?",22,650)
    text(598,166,"Million launches at 99% distant sign visibility")
    for n in range(1,9):
        y=198+28*n
        value=cert["results"][f"pure/100/0.01/{n}"]["n"]["0.999"][0]
        text(602,y,n,16,600)
        if value is None:
            text(640,y,"No certified gap",15,500,color=rust)
        else:
            width=value/220000
            box(640,y-14,f"{width:.2f}",16,teal if n==3 else blue)
            text(650+width,y,f"{value/1e6:.2f}",15,600)
    text(598,197,"Stages",14,550)
    text(598,458,"Ideal reference, matched term d = c, five delivery links",15)
    text(598,480,"Each added stage loses 0.1%. Every launch counts.",15)
    return "\n".join(z+["</g></svg>",""])
