"""Physical reserve histories with one surviving endpoint or independent reception."""
from fractions import Fraction as F

from .batch import plain, submit, tests
from .reserves import survey, RULES, BENEFIT

PARTS = [str(p)+str(e)+str(m) for p in (3, 6) for e in range(1, 9) for m in range(1, 9)]


def evaluate(k):
    if k == "tests":
        return tests("foundations.agency.preservation.test_reserves")
    x = survey(*map(int, k))
    flags = []
    v = x["joint"]["value"]
    if v < max(x[label]["value"] for label in ("energy", "maintenance", "mute")):
        flags.append("less access")
    if x["mute"]["value"] != x["wait"] or v > x["free"] or v < x["rare"]["value"]:
        flags.append("bounds")
    if (x["joint"]["survival"] < 2*x["wait"]) != bool(x["price"] and x["price"] < BENEFIT):
        flags.append("price")
    return plain(dict(flags=flags, **x))


def review(rows):
    flags = [k for k in PARTS if rows[k]["flags"]]
    report = {}
    for pulse in ("3", "6"):
        keys = [k for k in PARTS if k[0] == pulse]
        def beats(k, field):
            return F(rows[k]["joint"]["value"]) > F(rows[k][field])
        prices = [F(rows[k]["price"]) for k in keys if rows[k]["price"]]
        report[pulse] = dict(improved=sum(beats(k, "wait") for k in keys),
                             beats_paid=sum(beats(k, "paid") for k in keys),
                             both=[k for k in keys if beats(k, "wait") and beats(k, "paid")],
                             sacrificed=[k for k in keys if F(rows[k]["joint"]["survival"]) <
                                         2*F(rows[k]["wait"])],
                             cost_cut=None if not prices else str(min(prices)),
                             selection=[k for k in keys if F(rows[k]["joint"]["selection"])],
                             independent_leak=sum(bool(F(rows[k]["external"]["selection"]))
                                                  for k in keys))
    return dict(flags=flags, settings=len(PARTS), programs=len(RULES),
                tests=rows["tests"]["tests"], by_pulse=report)


if __name__ == "__main__":
    submit("keepbody", PARTS, ["keepsign.json", "body-plan.md", "reserves.py",
                              "test_reserves.py"], evaluate, review)
