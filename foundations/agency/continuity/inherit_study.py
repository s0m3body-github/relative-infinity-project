"""Every compression of the receiver's two local symbols before accepting a donor bit."""
from fractions import Fraction as F
from . import inherit as h
from .batch import plain, submit, tests

PARTS = [f"i{i}" for i in range(33)]


def evaluate(k):
    if k=="tests":
        return tests(__package__+".test_inherit")
    return plain(h.compare(F(int(k[1:]),32)))


def review(rows):
    flags = [k for k in PARTS if rows[k]["flags"]]
    if any(rows[k]["scores"]!=rows[PARTS[-i-1]]["scores"] for i,k in enumerate(PARTS)):
        flags.append("reversal")
    return dict(flags=flags,tests=rows["tests"]["tests"],same=rows["i0"],
                independent=rows["i16"],minimum=[rows[k]["scores"].index(rows[k]["scores"][-1])+1
                                              for k in PARTS])


if __name__=="__main__":
    submit("inherit",PARTS,["replacement-plan.md","frontier.py","inherit.py","test_inherit.py",
           "../lifetime/cell.py","../lifetime/forward.py","../lifetime/mark.py"],evaluate,review)
