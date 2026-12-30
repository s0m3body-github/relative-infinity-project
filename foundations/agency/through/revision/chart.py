"""Render the signed comparison at four changed connections."""
def draw(rows):
    points = sorted([x for r in rows.values() for x in r if x["k"] == 4],key=lambda x:x["b"])
    if [v["b"] for v in points] != list(range(33)):
        raise ValueError("chart coverage")
    def x(v):
        return 74+24*v
    def y(v):
        return 388-360*(v-2)
    items = ['<svg xmlns="http://www.w3.org/2000/svg" width="900" height="460" viewBox="0 0 900 460">',
             '<title>One receiver after four of 32 connections reverse</title>',
             '<desc>At eight rechecks the active receiver beats the upper bound for fixed lists.</desc>',
             '<rect width="900" height="460" fill="#fafaf8" rx="8"/>',
             '<g font-family="system-ui,sans-serif" fill="#192d3d">',
             '<text x="30" y="34" font-weight="650" font-size="21">When is it worth choosing after a warning?</text>']
    for tick in (2.,2.2,2.4,2.5,2.6,2.8):
        h = y(tick)
        items.append(f'<path d="M74 {h}h768" stroke="#bec9cf"/>')
        items.append(f'<text x="34" y="{h+5}" font-size="15">{tick:.1f}</text>')
    items.append(f'<path d="M74 {y(2.5)}h768" stroke="#5d6870" stroke-dasharray="6 4" stroke-width="1.7"/>')
    items.append('<text x="642" y="226" font-size="14">Incomplete tables ≤ 2.5</text>')
    for i in range(0,33,4):
        items.append(f'<text x="{x(i)}" y="411" font-size="15" text-anchor="middle">{i}</text>')
    items.append('<text x="458" y="441" text-anchor="middle" font-size="16">Connections checked again</text>')
    for col,name,color,pos in (("adaptive_ceiling","Perfect adaptive limit","#52568b",40),
                               ("active","Learner with noisy probes","#007265",300),
                               ("blind_ceiling","Perfect fixed-list limit","#b24b18",602)):
        coords = " ".join(f'{x(v["b"])},{y(v[col]):.3f}' for v in points)
        items.append(f'<path d="M{pos} 65h24" stroke="{color}" stroke-width="4"/>')
        items.append(f'<text x="{pos+32}" y="70" fill="{color}" font-size="15">{name}</text>')
        items.append(f'<polyline points="{coords}" stroke="{color}" stroke-width="3" fill="none"/>')
        if col!="adaptive_ceiling":
            h = y(points[8][col])
            items.append(f'<circle cx="{x(8)}" cy="{h}" r="5.5" fill="{color}" stroke="white"/>')
            items.append(f'<text x="{x(8)+10}" y="{h+20}" font-size="16" fill="{color}">{points[8][col]:.3f}</text>')
    items.append('</g></svg>')
    return '\n'.join(items)+'\n'
