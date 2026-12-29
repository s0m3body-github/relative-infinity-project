"""A three-valued receipt and a one-bit storage limit before the last acquisition."""
import json
from fractions import Fraction as F
from pathlib import Path
from itertools import product

from .batch import plain, submit, tests
from .cut import compare_cut

OLD = json.loads(Path(__file__).with_name("oddsbody.json").read_text())["results"]
PARTS = [str(x)+str(y) for x,y in product(range(1,9),repeat=2)]


def evaluate(k):
    if k == "tests":
        return tests("foundations.agency.odds.test_cut","foundations.agency.odds.test_finance")
    flags, result = [], {}
    for c,t in product((0,1),repeat=2):
        tag = str(c)+str(t)
        z = compare_cut(tuple(map(int,k)),bool(c),bool(t))
        prev = OLD["1"+tag+k[0]]["records"][k[1]+"2"]
        if z["full"] != F(prev["adaptive"]) or z["blank"] < F(prev["one"]):
            flags.append(tag)
        result[tag] = z
    return plain(dict(flags=flags,records=result))


def review(rows):
    flags = [k for k in PARTS if rows[k]["flags"]]
    report = {name:[k+tag for k in PARTS for tag,z in rows[k]["records"].items()
                    if F(z[name]) > F(z["full"])]
              for name in ("pool","blank","bit","one","negative","positive","presence")}
    return dict(flags=flags,tests=rows["tests"]["tests"],gap=report,exception=rows["71"]["records"])


if __name__ == "__main__":
    submit("oddsbit",PARTS,["body-plan.md","replay-plan.md","finance.py","test_finance.py",
           "oddsbody.json","cut.py","test_cut.py"],evaluate,review)
