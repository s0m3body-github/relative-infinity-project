"""Matched time and supplies. A return contact costs one and observes only a local switch."""
from fractions import Fraction as F
from itertools import product

from . import loan
from .batch import plain, submit, tests
from .flight import execute, replay_check

DURATIONS = (0,1,2,4,8,16,32)
SITES = (F(0),F(1,16),F(905,7497),F(1,8),F(1,4),F(1,2),F(1))
GRID = list(product(SITES,[*DURATIONS,"renewed","persistent"]))
PARTS = [f"d{i}" for i in range(len(GRID))]
ARMS = (("reserve","reserve","none"),("overwrite","overwrite","none"),
        ("loan","borrow","none"),("rebuild","empty","force"),
        ("keep","reserve","optional"),("force","borrow","force"),
        ("select","borrow","optional"))


def evaluate(k):
    if k=="tests":
        return tests(__package__+".test_return")
    z,delay = GRID[int(k[1:])]
    t = delay if isinstance(delay,int) else 4
    p = (1-F(7,8)**t)/2
    h = {"renewed":F(0),"persistent":F(1)}.get(delay,F(15,16)**t)
    flags,arms = [],{}
    for name,kind,price in ARMS:
        policy = loan.optimize(z,p,h,kind,price)
        flags.extend([name,*v] for v in replay_check(policy,z,p,h))
        record = execute(policy,z,p,h)
        arms[name] = dict(**record,controller=[policy["code"],policy["maps"],policy["rules"]])
    if any(v["score"]>arms["select"]["score"] for v in arms.values()):
        flags.append("dominance")
    if not h and arms["select"]["paid"]!=0:
        flags.append("stale")
    # Keep the no-delay program fixed, without retuning its decoder.
    frozen = loan.optimize(z,h=F(1),price="optional")
    arms["frozen"] = execute(frozen,z,p,h)
    if arms["frozen"]["score"]>arms["select"]["score"]:
        flags.append("frozen")
    return plain(dict(flags=flags,z=z,t=delay,p=p,h=h,arms=arms))


def review(rows):
    by_rate = [[rows[k]["z"],rows[k]["t"],rows[k]["arms"]["select"]["paid"]]
               for k in PARTS if F(rows[k]["arms"]["select"]["paid"])>0]
    return dict(flags=[k for k in PARTS if rows[k]["flags"]], tests=rows["tests"]["tests"],
                active=by_rate,strict=sum(F(rows[k]["arms"]["select"]["score"])>
                F(rows[k]["arms"]["loan"]["score"]) for k in PARTS))


if __name__=="__main__":
    submit("reread", PARTS, ["flight.py","test_return.py"], evaluate, review)
