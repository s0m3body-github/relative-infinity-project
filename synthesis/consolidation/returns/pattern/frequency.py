"""Cross the two generator derivatives with phase readings and the supplied reproduction."""
from itertools import product
import numpy as np
from rip_queue.data import sha
from rip_queue.science import evidence, verdict
from rip_queue.study_inputs import load
from .review import HERE,read
from . import motion as m


def slopes(law,a,s,h,n):
    x = m.grid(n,52)
    d = m.fraction(law)
    def state(a,s):
        v = m.observe(x,m.profile(x,a,s,d),d)
        return np.array([v["P"],v["Q"],v["E"]])
    da = (state(a+h,s)-state(a-h,s))/(2*h)
    ds = (state(a,s+h)-state(a,s-h))/(2*h)
    jacobian = np.stack([da,ds])
    v,omega = np.linalg.solve(jacobian[:,:2],jacobian[:,2])
    return dict(velocity=float(v),omega=float(omega),fixed_launch=float(da[2]/da[1]),
                E=float(state(a,s)[2]))


def evaluate():
    expected = {s["score"]:dict(recipe=s["study"]+"-score",revision=s["revision"],parameters={},
                count=s["total"]-1,after=s["inputs"]) for s in read("followup")["studies"]}
    packets,hashes = load(expected)
    scores = {}
    for study in read("followup")["studies"]:
        key = study["study"].removeprefix("recurring-")
        scores[key] = packets[study["score"]]["summary.json"]
        if scores[key]!=read(key) or scores[key]["archive"]["motion"]!=sha(HERE/"motion.py"):
            raise ValueError("archive changed")
    signals = scores["emission"]["groups"]
    trial = scores["formation"]["groups"]
    fields = {}
    for law,a,s in product(m.D,("0.60","0.85"),("-0.4","0","0.4")):
        tag = "/".join((law,a,s))
        grid = [slopes(law,float(a),float(s),h,n) for h,n in ((.002,48),(.001,48),(.001,96))]
        fine = grid[-1]
        rows = {}
        for k in ("0","0.001","0.004","0.016"):
            r = signals[tag+"/"+k]["grid"][-1]
            rows[k] = dict(phase=r["far"]["rate"],local=r["centre"]["rate"],
                           residual=r["far"]["rate"]-fine["omega"],
                           drift=r["far"]["velocity"]-fine["velocity"],
                           residual_wrong=r["far"]["rate"]-fine["fixed_launch"])
        fields[tag] = dict(grid=grid,rows=rows)
    anchor = fields["0/0.60/0"]
    other = fields["0/0.85/0"]
    def at_rest(k):
        source = anchor["rows"][k]["phase"]
        target = other["rows"][k]["phase"]
        def project(key):
            return source*other["grid"][-1][key]/anchor["grid"][-1][key]
        return dict(anchor=source,observed=target,slope=project("omega"),total=project("E"))
    report = read("reported")
    colleague = {}
    for width,values in report["values"].items():
        def reading(j):
            a,b = [trial[d+"/2.4/smooth/"+width]["grid"][j]["late"] for d in ("0","linear")]
            return dict(on_percent=a["fraction"]*100,off_percent=b["fraction"]*100,
                        predicted=a["rate"],observed=a["observed"])
        mid,last = reading(-2),reading(-1)
        colleague[width] = {key:dict(supplied=z,ours=last[key],delta=last[key]-z,
            step=last[key]-mid[key]) for key,z in values.items()}
    a,b = 1.219011,.558801
    rounded = dict(velocity=(a-b)/(a+b),rate=2*a*b/(a+b))
    return dict(inputs=hashes,reported=sha(HERE/"reported.json"),coasting=fields,
                transfer={k:at_rest(k) for k in ("0","0.001","0.004","0.016")},comparison=colleague,
                rounded=rounded,reported_receiver=report["receiver"])


if __name__=="__main__":
    evidence("comparison",evaluate())
    verdict("diagnostic")
