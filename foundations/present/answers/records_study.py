"""Individual settings, with the two registered visibility levels."""
from collections import Counter
from fractions import Fraction as F
from .packet import submit,tests
from .records import compare,SETTINGS

PARTS = [s+"-"+ "".join(map(str,t)) for s in ("ideal","noisy") for t in SETTINGS]


def evaluate(k):
    if k=="tests":
        return tests("foundations.present.answers.test_records",
                     "foundations.present.answers.test_cluster",
                     "foundations.present.answers.test_pair")
    s,t = k.split("-")
    return compare(tuple(map(int,t)),F(1) if s=="ideal" else F(4,5))


def review(rows):
    report = {}
    for s in ("ideal","noisy"):
        group = [rows[k] for k in PARTS if k.startswith(s)]
        report[s] = dict(orders=sum(row["orders"] for row in group),
                         varying=sum(len(row["linear"])>1 for row in group),
                         score_counts=dict(Counter(",".join(row["joint"]) for row in group)),
                         example=rows[s+"-0000"])
    return dict(flags=[] if all(x["orders"]==384 for x in report.values()) else ["order count"],
                tests=rows["tests"]["tests"],report=report)


if __name__=="__main__":
    submit("jointrecords",PARTS,["records.py","test_records.py","records-plan.md",
        "../__init__.py","pair.py","cluster.py","test_pair.py","test_cluster.py",
        "../../../repo/publication/diligence/papers/scope.py",
        "../../../repo/publication/diligence/papers/bancal.py"],evaluate,review)
