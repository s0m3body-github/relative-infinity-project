"""Recheck immutable slopes, portal calibrations and signed timing effects."""
from . import scheduled, sharing_tangent as q
from rip_queue.data import sha
from rip_queue.science import evidence, verdict
import json
import unittest


def chart(panel):
    ink,muted,teal,red = "#182f43","#526b7a","#007869","#a84725"
    parts = ['<svg xmlns="http://www.w3.org/2000/svg" width="900" height="490" viewBox="0 0 900 490">',
             '<title>How station location changes the measured differential acceleration</title>',
             '<desc>Radar clocks track the translation of the probe field. A coordinate clock shows little position dependence.</desc>',
             '<rect width="900" height="490" fill="#fafbfa"/><g font-family="DejaVu Sans,Arial,sans-serif">']
    def label(x,y,s,size=14,col=ink,anchor="start"):
        parts.append(f'<text x="{x}" y="{y}" text-anchor="{anchor}" font-size="{size}" fill="{col}">{s}</text>')
    def line(x,y,r,t,c,w=1):
        parts.append(f'<line x1="{x}" y1="{y}" x2="{r}" y2="{t}" stroke="{c}" stroke-width="{w}"/>')
    def X(r):
        return 106+35.5*(r-4)
    def Y(v):
        return 145-5600*v
    label(32,38,"Station location changes the radar reading",25)
    label(32,66,"Two reciprocal fields, range 64, source at ±384. Signed acceleration contrast η in percent.",15,muted)
    for n in (0,-1,-2,-3,-4,-5):
        y = Y(n/100)
        line(87,y,847,y,muted if n==0 else "#dce4e4")
        label(73,y+5,f"{n}%",14,muted,"end")
    for d in (4,8,12,16,24):
        label(X(d),450,str(d),14,ink,"middle")
    label(450,476,"Station distance from the initial probe centre",15,muted,"middle")
    for series,c,heading,left in (("translated",red,"Moving static profile",25),("coordinate",ink,"Coordinate standard",309),("actual",teal,"Station clock",601)):
        pts = [(X(d),Y(panel[f"-{d}_{series}"]["eta"])) for d in (4,8,12,16,24)]
        shape = " ".join(f"{x},{y}" for x,y in pts)
        if series!="actual":
            parts.append(f'<polyline points="{shape}" stroke="{c}" stroke-width="2.6" fill="none"/>')
            line(left+15,100,left+43,100,c,2.6)
        else:
            for d,(x,y) in zip((4,8,12,16,24),pts):
                size = 5600*panel[f"-{d}_actual"]["sensitivity"]
                line(x,y-size,x,y+size,c,2)
                line(x-7,y-size,x+7,y-size,c,1.5)
                line(x-7,y+size,x+7,y+size,c,1.5)
            for x,y in pts+[(left+29,100)]:
                parts.append(f'<circle cx="{x}" cy="{y}" r="5" fill="{c}" stroke="white" stroke-width="1"/>')
        label(left+52,105,heading,15,c)
    return "".join(parts)+"</g></svg>"


if __name__=="__main__":
    def load(f):
        return json.loads((scheduled.AREA/f).read_bytes())
    suite = unittest.defaultTestLoader.loadTestsFromName(__package__+".test_sharing_tangent")
    tests = unittest.TextTestRunner(verbosity=2).run(suite)
    flags = [] if tests.wasSuccessful() else ["tests"]
    previous = load("sharing_tangent_results.json")
    series = q.reduce(previous["rows"],flags)["series"]
    if any(v!=previous["series"][k] for k,v in series.items() if not k.endswith("_0")):
        flags.append("altered small gaps")
    station = load("station_clock_results.json")["eta"]["full_64"]
    radar_gap = max(abs(v["eta"]-station[k.replace("actual","translated")]["eta"])
                    for k,v in station.items() if k.endswith("actual"))
    cells = load("zero_echo_results.json")["series"]["one_AB_48"]
    a,b,c,d = [cells[k]["growth"]["limit"] for k in "ABCD"]
    checks = load("collective_checks_results.json")
    control = dict(added=100*(d-c),interaction=100*(d-c-b+a),relative=100*((d-c)/(b-a)-1))
    sources = {f:sha(scheduled.AREA/f) for f in ("collective_audit.py","sharing_tangent.py",
               "test_sharing_tangent.py","sharing_tangent_results.json","collective_checks_results.json",
               "station_clock_results.json","zero_echo_results.json")}
    evidence("summary",dict(sources=sources,tests=tests.testsRun,flags=flags,series=series,
             old_control=control,max_seed_change=max(checks["branches"].values()),
             recovered=len(checks["replaced"]),screening=checks["scale"]["eta"],
             radar_gap=radar_gap,svg=chart(station)))
    verdict("gap" if flags else "diagnostic")
