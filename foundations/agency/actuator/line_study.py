"""Certify remote indistinguishability and replay both one-bit designs."""
from fractions import Fraction as F
from .batch import plain, submit, tests
from .line import classes, paired, frozen_check

PARTS = list(map(str,range(33)))


def evaluate(k):
    if k=="tests":
        return tests("foundations.agency.actuator.test_line","foundations.agency.probes.test_latch")
    b = F(int(k),32)
    return plain(dict(flags=[],classes=classes(b),paired=paired(b),
                     original=frozen_check({"24":"1200","28":"1400"}[k]) if k in ("24","28") else None))


def review(rows):
    a = rows["32"]["classes"]
    expected = dict(remote=4,positive=3,post=8,both=16,loop=8,all=4)
    flags = [k for k in PARTS if rows[k]["classes"]!=(expected if k!="0" else dict.fromkeys(a,1))]
    return dict(flags=flags,tests=rows["tests"]["tests"],classes=a,
                old={k:rows[k]["original"]["display"] for k in ("24","28")})


if __name__=="__main__":
    submit("motorline",PARTS,["test_line.py","../probes/test_latch.py"],evaluate,review)
