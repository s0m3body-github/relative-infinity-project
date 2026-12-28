"""Survival by true wiring, with and without a single movement bit."""
from fractions import Fraction as F
from .batch import submit,tests
from .balance import trial

CASES = {f"{read}{debit}{equal}":(read,debit,equal,None)
         for read in ("hit","all","none") for debit in range(1 if read=="none" else 2)
         for equal in (0,1)}
CASES.update({name:(read,0,0,kind) for name,read,kind in (
              ("favoured","none","bias"),("forgot","none","fair"),
              ("saved","orientation","fair"),("report","hit","report"),
              ("constant","all","constant"))})


def evaluate(k):
    if k=="tests":
        return tests(__package__+".test_balance")
    return trial(*CASES[k])


def review(rows):
    flags = [k for k in CASES if rows[k]["flags"]]
    if rows["saved"]["pooled"]!=rows["favoured"]["pooled"]:
        flags.append("orientation")
    if F(rows["hit01"]["pooled"])!=F(610566873228459,2**54):
        flags.append("balanced")
    return dict(flags=flags,tests=rows["tests"]["tests"],
                values={k:rows[k]["percent"] for k in CASES})


if __name__=="__main__":
    submit("survivors",list(CASES),["balance-plan.md","cell.py","planner.py","mark.py",
           "forward.py","selection.py","balance.py","test_balance.py"],evaluate,review)
