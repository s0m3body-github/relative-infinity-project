"""Independently check minority logic, recurrence, endpoint and interior costs."""
from .batch import submit,tests
from .lamp import scan,verify_block

PARTS = [str(n) for n in range(36)]


def evaluate(k):
    if k=="tests":
        return tests("foundations.agency.through.feedback.test_lamp")
    n = int(k)
    return verify_block(n+1) if n<18 else scan(n-18)


def review(rows):
    a,b = ([rows[k] for k in keys] for keys in (PARTS[:18],PARTS[18:]))
    return dict(flags=[] if all(x["price"]["mean"]>=x["price"]["lower"] for x in b)
                else ["bound"],tests=rows["tests"]["tests"],words=sum(x["words"] for x in a),
                grid=sum(x["grid"] for x in b),worst=max(x["deviation"] for x in b),
                mean_repeat=max(x["mean_repeat"] for x in b),
                examples=[b[i]["price"] for i in (0,4,8,11,17)])


if __name__=="__main__":
    submit("looplamp",PARTS,["target.md","lamp.py","test_lamp.py"],evaluate,review)
