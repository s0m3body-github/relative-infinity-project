"""Look beyond the point of largest benefit for every winning hardware setting."""
from .batch import plain, submit, tests
from .front_study import PARTS
from .sides import investigate


def evaluate(k):
    if k == "tests":
        return tests("foundations.agency.receipts.test_sides",
                     "foundations.agency.receipts.test_front")
    return plain(investigate(k))


def review(rows):
    flags = [k for k in PARTS if rows[k]["flags"]]
    report = dict(positive=[], strict_both=[], excluded=[], partial=[], unresolved=[], isolated=[])
    for k in PARTS:
        pieces = rows[k]["pieces"]
        hits = [v["witness"] for v in pieces if "witness" in v]
        counts = sum("witness" not in v and "exclude" not in v for v in pieces)
        if hits:
            report["positive"].append(k)
            if any(z["strict_both"] for z in hits):
                report["strict_both"].append(k)
        elif any(rows[k]["points"].values()):
            report["isolated"].append(k)
        elif not counts:
            report["excluded"].append(k)
        if counts:
            report["unresolved"].append([k,counts])
        if any(z["open"] != v["ends"] for v in pieces if (z:=v.get("witness"))):
            report["partial"].append(k)
    return dict(flags=flags, tests=rows["tests"]["tests"], report=report)


if __name__ == "__main__":
    submit("receiptsides", PARTS, ["use-plan.md", "bridge.py", "use.py", "price-plan.md",
           "price.py", "receiptprice.json", "survival-plan.md", "front.py", "test_front.py",
           "front_study.py", "receiptfront.json", "sides-plan.md", "sides.py",
           "test_sides.py"], evaluate, review)
