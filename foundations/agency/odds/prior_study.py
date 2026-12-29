"""Compare single-lifetime experiments with and without station losses."""
from fractions import Fraction as F

from .batch import plain, submit, tests
from .prior import check, gates

PARTS = list(map(str,range(97)))


def evaluate(k):
    if k == "tests":
        return tests("foundations.agency.odds.test_prior",
                     "foundations.agency.receipts.test_lottery")
    full, paid = check(int(k),False), check(int(k),True)
    return plain(dict(flags=full["flags"]+paid["flags"], full=full, mortal=paid))


def review(rows):
    flags = [k for k in PARTS if rows[k]["flags"]]
    if gates() != (F(3,64),F(1,64)):
        flags.append("task")
    for k in PARTS:
        if F(rows[k]["full"]["loss"]) > F(rows[k]["mortal"]["loss"]):
            flags.append("censor")
        if int(k) and any(F(rows[k][tag]["loss"]) > F(rows[str(int(k)-1)][tag]["loss"])
                          for tag in ("mortal","full")):
            flags.append("monotone")
    return dict(flags=flags, tests=rows["tests"]["tests"],
                display={k: {t: [float(F(z[j])) for j in ("loss","last","fresh","separation")]
                             +[float(F(z["lower"][0]))]
                             for t,z in rows[k].items() if t != "flags"}
                         for k in ("0","1","2","4","8","16","32","64","96")})


if __name__ == "__main__":
    submit("oddsprior", PARTS, ["test_prior.py", "../receipts/test_lottery.py",
           "../receipts/lottery.py", "../receipts/sides.py", "../receipts/front.py",
           "../receipts/front_study.py"], evaluate, review)
