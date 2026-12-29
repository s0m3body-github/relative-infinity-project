"""Exact entropy comparisons and an independently scored local receiver."""
from collections import Counter
from itertools import product
from math import comb, fsum
from .batch import submit, tests
from .returns import compare, direct, truth, history

PARTS = [str(i) for i in range(32)]


def evaluate(k):
    if k == "tests":
        return tests("foundations.agency.through.test_return",
                     "foundations.agency.shared.lag.test_ports")
    census = Counter()
    for code in range(int(k), 1 << 16, len(PARTS)):
        x = truth(4, code)
        low, high, _ = compare(x)
        census.update({"rules":1, "balanced":sum(x) == 8,
                       "lower_equal":low, "upper_equal":high, "both":low and high})
    return dict(flags=[], census=census)


def links(distance, route, table):
    joint = Counter()
    toggled = used = 0
    early = set()
    for word, spare in product(range(16), repeat=2):
        histories = [history(distance, route, table, word, spare, j) for j in (0,1)]
        early.update(tuple(h[:-2]) for h in histories)
        (reply, action), (_, flipped) = [h[-1] for h in histories]
        toggled += flipped != action
        joint[reply, action] += 1
        # The internal selector determines which of two cells is consulted first.
        for pair in product((0,1), repeat=2):
            first, second = pair[action], pair[1-action]
            used += first != pair[1-action]
            if (first | second) != max(pair):
                raise ArithmeticError("changed task")
    original = [history(distance, route, table, w, 0)[-1][1] for w in range(16)]
    return dict(early=len(early), by_record=[joint[r,a] for r,a in product((0,1),repeat=2)],
                remote_toggles=toggled, changed_first_reads=used, open_signal=direct(original, 4))


def review(rows):
    flags = []
    summary = {k:sum(rows[p]["census"][k] for p in PARTS)
               for k in rows["0"]["census"]}
    if summary != dict(rules=65536, balanced=12870, lower_equal=10, upper_equal=4, both=2):
        flags.append("extremizers")
    values = {}
    circuits = {"block":0, "pass":0xaaaa, "parity":0x6996, "all":0x8000, "three_or_more":0xe880}
    for name, code in circuits.items():
        gate = truth(4, code)
        profile = [direct(gate, k) for k in range(5)]
        values[name] = dict(by_size=profile, half=fsum(comb(4,k)*y for k,y in enumerate(profile))/16)
    if values["parity"]["half"] != 15/16 or values["pass"]["half"] != .5:
        flags.append("opening")
    distances = [1,2,4,8,16,32]
    routes = {}
    for route in ("loop","wire","replay","blocked","unused"):
        runs = [links(d,route,truth(4,0x6996)) for d in distances]
        row = routes[route] = runs[0]
        if (row["early"] != 1 or row["remote_toggles"] != 256*(route=="loop")
                or row["open_signal"] != int(route in ("loop","wire"))
                or row["changed_first_reads"] != 512 or any(z!=row for z in runs)):
            flags.append(route)
    if any(routes[k]["by_record"] != [128,0,0,128] for k in ("loop","wire","replay")):
        flags.append("ordinary return")
    return dict(flags=flags, tests=rows["tests"]["tests"], census=summary, routes=routes,
                profiles=values, first_use=[2*d+1 for d in distances])


if __name__ == "__main__":
    submit("throughreturn", PARTS, ["returns.py","test_return.py"], evaluate, review)
