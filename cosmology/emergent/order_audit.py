"""Recover the immutable energy controls and audit both order conventions."""
from . import scheduled, potential_sign as q
from rip_queue.science import evidence, verdict
from rip_queue.data import sha
import json
import unittest


def chart(series):
    def xy(x,y):
        return 84+x*2.85,372-367*y
    def label(x,y,t,col="#192e45",fs=14,anchor="start"):
        lines.append(f'<text x="{x}" y="{y}" text-anchor="{anchor}" font-size="{fs}" fill="{col}">{t}</text>')
    lines = ['<svg xmlns="http://www.w3.org/2000/svg" width="900" height="460" viewBox="0 0 900 460"><title>One observer times two signal orders</title><desc>For one directed lap, the AB pair always completes later when local reflection comes first. The antipodal control is consistent with zero.</desc><rect width="900" height="460" fill="#fafbfa"/><g font-family="DejaVu Sans,Arial,sans-serif">']
    label(26,35,"Which sequence finishes later?",fs=24)
    label(26,62,"Local reflection first minus one circuit first, in cycles of the moving A clock",fs=15)
    for i in range(5):
        _,y = xy(0,i/5)
        lines.append(f'<path d="M84 {y} H814" stroke="#cfdae2"/>')
        label(68,y+5,f"{i/5:.1f}",anchor="end")
    for d in range(0,257,32):
        label(xy(d,0)[0],400,str(d),anchor="middle")
    label(440,438,"Common start event in simulation time",anchor="middle")
    for loc,title,col,k,field in [(28,"Stronger","#006953","right_dense","marks1"),
            (183,"Weaker","#34549e","right_light","marks1"),(322,"Feedback off","#b04c18","right_off","marks1"),
            (505,"Rigid gap","#90497f","right_dense","rigid1"),(654,"Opposite sites","#52616f","opposite_dense","marks1")]:
        label(loc+29,97,title,col)
        lines.append(f'<path d="M{loc} 92 h22" stroke="{col}" stroke-width="3"/>')
        v = series["split_AB_96_"+k][field]["phase"]["values"]
        pts = [xy(i*16,y) for i,y in enumerate(v)]
        path = " ".join(f"{x:.2f},{y:.2f}" for x,y in pts)
        lines.append(f'<polyline points="{path}" stroke-width="2.5" stroke="{col}" fill="none"/>')
        lines.extend(f'<circle cx="{x}" cy="{y}" r="2.7" fill="{col}"/>' for x,y in pts)
    return "".join(lines)+"</g></svg>"


if __name__=="__main__":
    def load(f):
        return json.loads((scheduled.AREA/f).read_bytes())
    suite = unittest.defaultTestLoader.loadTestsFromNames(
        [__package__+".test_"+k for k in ("potential_sign","scale_release","field_fall","local_echo",
            "background_binding","binding_order","signal_order","fall_limit","screen_array","screen_moment")])
    result = unittest.TextTestRunner(verbosity=2).run(suite)
    flags = [] if result.wasSuccessful() else ["tests"]
    packets = load("potential_sign_inputs.json")
    rows = {p["parameters"]["part"]:p["row"] for p in packets}
    src = packets[0]["sources"]
    recipe = scheduled.ROOT/"rip_queue/recipes/recurring-cosmos-potential-sign-run.json"
    assert len(rows)==len(packets)==36 and sha(recipe)==src["study_recipe"]
    assert set(rows)==set(json.loads(recipe.read_bytes())["parameters"]["part"]["choices"])
    assert all(p["sources"]==src for p in packets)
    for file,h in src.items():
        if file not in ("study_recipe","potential_sign.py","test_potential_sign.py"):
            assert sha(scheduled.AREA/file)==h
    new = q.reduce(rows,flags)
    seq = load("signal_order_results.json")["series"]
    if any(v["replay"]>1.e-9 for v in seq.values()):
        flags.append("missing replay")
    for k,v in seq.items():
        for key in ("marks1","marks2"):
            for channel in ("dt","phase"):
                z = v[key][channel]["signs"]
                if z!=[0 if "opposite" in k else 1]*17:
                    flags.append(k+" "+key+" "+channel)
    hashes = {k:sha(scheduled.AREA/k) for k in ("order_audit.py","potential_sign.py",
            "potential_sign_inputs.json","test_potential_sign.py","signal_order_results.json")}
    evidence("summary",dict(sources=hashes,tests=result.testsRun,flags=flags,svg=chart(seq),**new))
    verdict("gap" if flags else "diagnostic")
