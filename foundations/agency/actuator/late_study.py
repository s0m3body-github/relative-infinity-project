"""Can the receiver collect before the external objective is specified?"""
from .batch import plain, submit, tests
from .late import check
from .meter import LEVELS

PARTS = [str(j)+str(r)+str(k) for j in LEVELS for r in (7,8) for k in (2,3,4,6)]


def evaluate(k):
    if k=="tests":
        return tests("foundations.agency.actuator.test_late","foundations.agency.actuator.test_chain")
    data = check(*map(int,k),10)
    return plain(dict(flags=["order"] if data["violations"] else [],**data))


def review(rows):
    return dict(flags=[k for k in PARTS if rows[k]["violations"]],tests=rows["tests"]["tests"],
                totals={name:sum(rows[k][name] for k in PARTS)
                        for name in ("kinks","evaluations","states","violations")})


if __name__=="__main__":
    submit("motorlate",PARTS,["meter.py","chain.py","chain-plan.md","late.py",
           "test_late.py","test_chain.py"],evaluate,review)
