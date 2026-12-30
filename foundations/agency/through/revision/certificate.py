"""Verify matching inputs and threshold crossings independently from the search."""
from fractions import Fraction as F
from itertools import combinations, product
from math import comb, isqrt
import json
from pathlib import Path
from . import independent, sharing
from .replay import same

PARTS = [str(n) for n in range(2,65)]
SCALE = 2**96


def law(n, rows):
    pairs = [(k,F(v)) for k,v in rows]
    if sum(w for _,w in pairs)!=1 or any(w<0 or k<0 or 2*k>n for k,w in pairs):
        raise ValueError("invalid mixture")
    return pairs


def word_prob(n, rows, word):
    return sum((w/(2*comb(n,k)) for i,w in rows for k in (i,n-i) if k == sum(word)), F(0))


def confirm(n, low, high, quality):
    a,b = law(n,low),law(n,high)
    def interval(pairs):
        z = sum(w*isqrt(8*((n-k)**2+k**2)*SCALE**2) for k,w in pairs)
        return quality*z/(n*SCALE),quality*(z+1)/(n*SCALE)
    def marginals(pairs):
        # Count completions of one fixed three-bit prefix under each list size.
        return [sum(w*F(comb(n-3,k-j),2*comb(n,k)) for i,w in pairs for k in (i,n-i)
                    if 0<=k-j<=n-3) for j in range(4)]
    if marginals(a)!=marginals(b):
        raise ValueError("unequal triple")
    if n<=8:
        for triple in combinations(range(n),3):
            mass = [F(0)]*8
            for word in product((0,1), repeat=n):
                pos = sum(word[i] << j for j,i in enumerate(triple))
                mass[pos] += word_prob(n,a,word)-word_prob(n,b,word)
            if any(mass):
                raise ArithmeticError("triple")
    l,h = interval(a),interval(b)
    if not l[1] < F(5,2) < h[0]:
        raise ArithmeticError("no crossing")
    return dict(low=list(map(str,l)),high=list(map(str,h)),triple_laws=comb(n,3))


def initial():
    return confirm(8,[[0,"7/12"],[4,"5/12"]],[[0,"1/21"],[1,"20/21"]],F(1))


def trial(part):
    archive = json.loads(Path(__file__).with_name("sharing.json").read_text())
    row = sharing.trial(part)
    same(archive["results"][part],dict(data=row,flags=[]))
    z = row["search"]
    if not z:
        return None
    quality = 1-2*independent.focal(32,4,8,F(1,8),5)
    result = confirm(int(part),z["low_law"],z["high_law"],quality)
    for k in ("low","high"):
        same(z[k+"_noisy"],float(F(result[k][0])))
    return result


def review(rows):
    archive = json.loads(Path(__file__).with_name("sharing.json").read_text())
    same(archive["flags"],{})
    same(archive["audit"],sharing.review({p:archive["results"][p]["data"] for p in PARTS}))
    return dict(flags=[],initial=initial(), four=rows["4"],
                successes=[int(p) for p in PARTS if rows[p] is not None])


if __name__ == "__main__":
    print(review({p:trial(p) for p in PARTS}))
