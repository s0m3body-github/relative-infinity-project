"""Compare purchased practice to every fixed schedule, including skipping."""
from fractions import Fraction as F
from itertools import product
from .batch import plain, submit, tests
from .finance import compare

PARTS = [str(x)+str(y)+str(z)+str(k) for x,y,z,k in
         product((1,3),(0,1),(0,1),range(1,9))]


def evaluate(k):
    if k == "tests":
        return tests("foundations.agency.odds.test_finance",
                     "foundations.agency.receipts.test_use")
    fee,copy,trust,e = map(int,k)
    records = {str(m)+str(n):compare((e,m),n,fee,bool(copy),bool(trust))
               for m in range(1,9) for n in range(1,5)}
    return plain(dict(flags=[],records=records))


def review(rows):
    flags = [k for k in PARTS if rows[k]["flags"]]
    report = {}
    for fee in ("1","3"):
        for n in "1234":
            cases = [(k,t,z) for k in PARTS if k[0]==fee
                     for t,z in rows[k]["records"].items() if t[1]==n]
            def beats(other,ref="adaptive"):
                d,k,t = max((F(z[other])-F(z[ref]),k,t) for k,t,z in cases)
                count = sum(F(z[other])>F(z[ref]) for _,_,z in cases)
                return [count,k,t,str(d)]
            report[fee+n] = dict(improve=beats("blind"), flexible=beats("fixed"),
                                 repeat=beats("one"),count=beats("bit","count"),
                                 width=max(z["width"] for k,t,z in cases))
    return dict(flags=flags,tests=rows["tests"]["tests"],report=report)


if __name__ == "__main__":
    submit("oddsbody",PARTS,["body-plan.md","finance.py","test_finance.py",
           "../receipts/test_use.py"],evaluate,review)
