"""Challenge the sharp intervals with biased and sign-symmetric preparations."""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations_with_replacement, islice
from math import comb
from .batch import submit,tests
from .pairs import (CHANGE, PASS, blind, bounds, decode, dot, log, moments, optimize,
                    sample, zero_bounds)

PARTS = [str(i) for i in range(32)]


def reverse(code):
    i,j = divmod(code,6)
    return 6*(i^1)+(j^1)


def evaluate(k):
    if k=="tests":
        return tests("foundations.agency.through.pulses.test_pairs","foundations.agency.through.test_tag")
    counts = Counter()
    best = {}
    seen = set()
    for codes in islice(combinations_with_replacement(range(36),3),int(k),None,len(PARTS)):
        for balanced in (False,True):
            source = codes+tuple(map(reverse,codes)) if balanced else codes
            world = sample(source)
            obs = decode(log(world))
            if obs!=moments(world):
                raise ArithmeticError("command reconstruction")
            e = dot(CHANGE,world)
            true = dot(PASS,world)
            if balanced:
                key = (obs,e)
                if key in seen:
                    continue
                seen.add(key)
            singles = blind(obs)
            products, _ = bounds(obs)
            sharp, cert = bounds(obs,e)
            minimum, _ = optimize(obs,CHANGE)
            # Opposing inputs at the same switch, uniform over the four starts.
            dispute = (1-obs[7]-obs[11]+obs[15])*F(1,2)
            cheap = max(singles[0],dispute-e), min(singles[1],dispute+e)
            if not (minimum<=e and singles[0]<=products[0]<=sharp[0]<=true<=sharp[1]<=
                    products[1]<=singles[1] and cheap[0]<=sharp[0]<=sharp[1]<=cheap[1]):
                raise ArithmeticError(source)
            if balanced:
                if (*products,minimum)!=zero_bounds(obs) or sharp!=products:
                    raise ArithmeticError("zero means")
                counts["symmetric_checks"] += 1
                continue
            counts.update(dict(worlds=1,capped_identified=sharp[0]==sharp[1],
                               improved_on_singles=singles!=sharp,
                               improved_on_dispute=cheap!=sharp,
                               improved_by_cap=products!=sharp))
            for name,broad in [("cap",products),("products",cheap)]:
                gain = broad[1]-broad[0]-sharp[1]+sharp[0]
                if gain>0 and (name not in best or gain>F(best[name]["gain"])):
                    best[name] = dict(gain=str(gain), source=source, means=list(map(str,obs)),
                         cap=str(e), least_drift=str(minimum), truth=str(true),
                         one=list(map(str,singles)), crude=list(map(str,cheap)),
                         paired=list(map(str,products)), combined=list(map(str,sharp)),cert=cert)
    return dict(flags=[],counts=counts,best=best)


def review(rows):
    counts = {k:sum(rows[p]["counts"].get(k,0) for p in PARTS) for k in rows["0"]["counts"]}
    flags = [] if counts["worlds"]==comb(38,3) else ["incomplete"]
    examples = {}
    for kind in ("products","cap"):
        candidates = [rows[p]["best"][kind] for p in PARTS if kind in rows[p]["best"]]
        if candidates:
            examples[kind] = max(candidates,key=lambda x:F(x["gain"]))
    return dict(flags=flags,tests=rows["tests"]["tests"],counts=counts,best=examples)


if __name__=="__main__":
    submit("pulsepairs",PARTS,["pairs.py","test_pairs.py","../tag.py","../test_tag.py"],evaluate,review)
