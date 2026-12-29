"""Compare the timing interpretation with archived two-interface experiments."""
from pathlib import Path
import json
from fractions import Fraction as F

from .batch import plain, submit, tests
from .echo import comparison, prediction
from ..actuator.meter import LEVELS

PARTS = [str(j)+str(m) for j in LEVELS for m in (0,1,2,3,5,12)]


def evaluate(k):
    if k=="tests":
        return tests("foundations.agency.drift.test_echo","foundations.agency.drift.test_channel")
    j,m = int(k[0]),int(k[1:])
    rows = comparison(j,m)
    old = Path(__file__).parent.parent/"actuator"/"motorpick.json"
    if m==12:
        prev = json.loads(old.read_text())["results"][str(j)+"8"]["rows"]
        if any((row["best"],row["fixed"])!=(F(prev[str(n)]["signed"]),F(prev[str(n)]["fixed"]))
               for n,row in rows.items()):
            raise ArithmeticError("previous comparisons")
    return plain(dict(flags=[],rows=rows,assumed={n:prediction(j,n) for n in (1,5,17,65,257)}
                      if m==0 else {}))


def review(rows):
    flags = []
    for j in LEVELS:
        for i,k in zip((0,1,2,3,5),(1,2,3,5,12)):
            for n in range(1,13):
                if F(rows[str(j)+str(i)]["rows"][str(n)]["best"])>F(
                        rows[str(j)+str(k)]["rows"][str(n)]["best"]):
                    flags.append([j,i,k,n])
    return dict(flags=flags,tests=rows["tests"]["tests"],cases=sum(
                len(rows[k]["rows"]) for k in PARTS),
                strict=sum(F(z["best"])>F(z["fixed"]) for k in PARTS for z in rows[k]["rows"].values()))


if __name__=="__main__":
    submit("driftecho",PARTS,["echo.py","pairs.py","test_echo.py","test_channel.py"],evaluate,review)
