"""Count paths for a balanced caesium return and score the two printed curves."""
from collections import Counter, defaultdict
from cmath import exp
import csv
from itertools import product
from pathlib import Path

HERE = Path(__file__).parent
FORWARD = ((1, 1), (-1, 1))
REVERSE = ((1, -1), (1, 1))


def routes():
    # The prepared (1,i) state splits equally. The last spin rotation drops
    # out of a spin-summed reading. At the turn two shifts share one spin.
    for choices in product((0, 1), repeat=11):
        spins = choices[:6] + choices[5:]
        moves = [(-1)**(step + spin) for step, spin in enumerate(spins)]
        if moves[5] != -moves[6]:
            raise ValueError("the two turnaround shifts must cancel")
        amplitude = 1j**choices[0]
        for j in range(1, len(choices)):
            coin = FORWARD if j < 6 else REVERSE
            amplitude *= coin[choices[j]][choices[j-1]]
        yield sum(moves)//2, spins[-1], sum(spins), amplitude


def interfere(phase):
    # Constant relative phase per shift. The bound below permits arbitrary
    # phases on the routes, even when no constant phase can generate them.
    amps = defaultdict(complex)
    n = 0
    for site, spin, count, sign in routes():
        amps[site, spin] += sign * exp(1j*count*phase)
        n += 1
    return {i: sum(abs(amps[i, j])**2 for j in (0, 1))/n for i in range(-6, 7)}


def compare():
    counts = Counter(site for site, *_ in routes())
    upper = counts[5]**2 / counts.total()
    with (HERE / "return.csv").open(newline="") as stream:
        bins = {int(r["site"]): dict(observed=float(r["observed"]), se=float(r["se"]))
                for r in csv.DictReader(stream)}
    if sorted(bins) != list(range(-6, 7)):
        raise ValueError("expected the thirteen return bins")
    misses = {}
    lines = (HERE / "curves.txt").read_text().splitlines()
    for name, line in zip(("homogeneous", "thermal"), lines, strict=True):
        misses[name] = []
        for i, point in zip(range(-6, 7), line.split(" L "), strict=True):
            y = float(point.split()[1])
            row = bins[i]
            row[name] = .5*(y - 5721.015625)/(7528.476562 - 5721.015625)
            z = (row[name] - row["observed"])/row["se"]
            row[name + "_z"] = z
            if abs(z) > 2:
                misses[name].append(i)
    p, e = bins[5]["observed"], bins[5]["se"]
    return dict(bins=bins, misses=misses, routes=counts.total(), at_five=counts[5],
                upper=upper, lower_edge=p-2*e, bound_z=(upper-p)/e)


if __name__ == "__main__":
    import json
    print(json.dumps(compare(), indent=2, allow_nan=False))
