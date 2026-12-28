"""Compare recording orders at all optimal-program transitions."""
from .batch import submit, tests
from . import order

PARTS = [f"r{i}" for i in range(8)]


def evaluate(k):
    if k=="tests":
        return tests(__package__+".test_order")
    left,right = [order.regions(int(k[1:]),m) for m in (5,6)]
    return dict(flags=[] if left==right else ["maintenance"],lines=left)


def review(rows):
    result = order.certificate([rows[k]["lines"] for k in PARTS])
    result["tests"] = rows["tests"]["tests"]
    return result


if __name__=="__main__":
    submit("order",PARTS,["replacement-plan.md","order-plan.md","frontier.py","inherit.py",
           "test_order.py","order.py","../lifetime/cell.py","../lifetime/forward.py",
           "../lifetime/mark.py"],evaluate,review)
