"""All starts at both prices and residence times, including an optional two-pass terminal route."""
from fractions import Fraction as F
from itertools import product
from .batch import plain, submit, tests
from .budget import Case
from .meter import LEVELS

PARTS = [str(j)+str(f)+str(loop) for j,f,loop in product(LEVELS,(1,3),(0,1))]


def evaluate(k):
    if k=="tests":
        return tests("foundations.agency.actuator.test_budget","foundations.agency.actuator.test_meter")
    c = Case(*map(int,k))
    return plain(dict(flags=[],rows={f"{e}{m}{n}":c.row((e,m),n)
             for n,e,m in product(range(1,7),range(1,9),range(1,9))}))


def review(rows):
    report = {}
    for fee in "13":
        for loop in "01":
            data = [(k,t,z) for k in PARTS if k[1:]==fee+loop for t,z in rows[k]["rows"].items()]
            def hits(name):
                val = [(F(z["active"][0])-F(z[name] if name=="low" else z[name][0]),k,t)
                       for k,t,z in data]
                return (sum(x>0 for x,k,t in val),max(val),
                        min((int(t[2]) for x,k,t in val if x>0),default=None))
            report[fee+loop] = {key:hits(key) for key in ("skip","available","low")}
            if loop=="1":
                report[fee+loop]["late_switch"] = sum(F(z["skip"][0])>max(F(z["oracle"])/2,
                                                            F(z["twice"])) for k,t,z in data)
    flags = []
    for k in PARTS:
        if k[2]!="1":
            continue
        for t,z in rows[k]["rows"].items():
            if F(z["active"][0])<F(rows[k[:2]+"0"]["rows"][t]["active"][0]):
                flags.append((k,t))
    return plain(dict(flags=flags,tests=rows["tests"]["tests"],cases=sum(len(rows[k]["rows"])
                       for k in PARTS),report=report))


if __name__=="__main__":
    submit("motorcost",PARTS,["meter.py","budget.py","test_budget.py","test_meter.py",
           "issued/test-result.json","issued/budget.py.txt","issued/test_budget.py.txt",
           "issued/budget_study.py.txt"],
           evaluate,review)
