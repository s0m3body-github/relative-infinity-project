"""Indefinite extension and sensitivity to the size of one energy drain."""
import json
from pathlib import Path
from fractions import Fraction as F
from .batch import plain,submit,tests
from .tail import certify,verify

PARTS = ["D"+str(i) for i in range(1,9)]+["E"+str(i) for i in range(13)]+["half"]


def evaluate(k):
    if k=="tests":
        return tests("foundations.agency.uncalibrated.test_tail","foundations.agency.uncalibrated.test_reserve")
    if k[0]=="D":
        old = json.loads(Path(__file__).with_name("lawreserve.json").read_text())["results"]
        data = {}
        for e in (2,4,6,8):
            for m in range(1,9):
                issued = old[str(e)+k[1]]["data"][str(m)][0]
                res = certify((e,m),int(k[1]))
                if res["verified"] and (issued["first"] is None or
                                        issued["wins"]!=97-issued["first"] or issued["first"]>res["fromWait"]):
                    raise ArithmeticError("conflict with finite scan")
                data[str(e)+str(m)] = res
        return plain(dict(flags=[],data=data))
    eta = F(1,2) if k=="half" else F(1,10**int(k[1:])) if k!="E0" else F(0)
    return plain(dict(flags=[],eta=eta,**verify(eta)))


def review(rows):
    eta = {row["eta"]:[row["first"],row["last"],row["peak"]] for row in rows.values() if "eta" in row}
    verified = [s for row in rows.values() for s in row.get("data",{}).values() if s["verified"]]
    return dict(flags=[],tests=rows["tests"]["tests"],verified=len(verified),
                latest=max((s["fromWait"] for s in verified),default=None),full=rows["D2"]["data"]["88"],
                forward=sum(row.get("checks",0) for row in rows.values()),wins=eta,example=rows["E0"]["points"])


if __name__=="__main__":
    submit("lawtail",PARTS,["tail.py","body.py","reserve.py","trace.py","test_tail.py","test_reserve.py",
                          "reserve-plan.md","price-plan.md","lawreserve.json"],evaluate,review)
