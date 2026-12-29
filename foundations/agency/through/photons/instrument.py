"""Separate a raw rate sweep from an estimated four-element detector matrix."""
from pathlib import Path
from fractions import Fraction as F
from hashlib import sha256
from math import comb

RAW = Path(__file__).with_name("Detector_bias_countrate.csv")
EXPECTED = "b54054d03576e47579178593424c0ddc0c9321e444a4ba545a7a5abeb8270fb8"
# Thiele et al., arXiv:2410.08908, Table 3. Units of .001.
TABLE = ((1000,0,0,0,0),(300,682,17,0,0),(90,529,372,9,0),(27,313,519,139,3),
         (8,167,500,295,30),(2,85,412,417,84),(1,42,312,487,158),
         (0,20,225,510,245),(0,10,157,498,335),(0,5,107,465,423),(0,2,72,421,505))


def scan():
    if sha256(RAW.read_text().replace("\n","\r\n").encode()).hexdigest()!=EXPECTED:
        raise ValueError("trigger input")
    rows = [list(map(int,line.split())) for line in RAW.read_text().splitlines() if line.strip()]
    if len(rows)!=3 or rows[0]!=list(range(0,1800,10)):
        raise ValueError("sweep geometry")
    return {str(mv):dict(on=lit,off=dark,difference=lit-dark)
            for mv,lit,dark in zip(*rows,strict=True)}


def shift(v):
    out = list(v)
    for i in (1,2,3):
        out[i] -= v[i]/40
        out[i+1] += v[i]/40
    return out


def matrix(n):
    v = [F(1)]+[F(0)]*4
    for _ in range(n):
        for i in range(3,-1,-1):
            step = F(7*(4-i),40)*v[i]
            v[i] -= step
            v[i+1] += step
    return shift(v)


def inclusion(n):
    # Choose the occupied cells, exclude configurations missing any one of them.
    return shift([comb(4,i)*sum((-1)**(i-j)*comb(i,j)*F(12+7*j,40)**n
                                for j in range(i+1)) for i in range(5)])


def audit():
    rates = scan()
    simulated = [matrix(n) for n in range(11)]
    if simulated!=[inclusion(n) for n in range(11)]:
        raise ArithmeticError("occupancy")
    diffs = [[float(x-F(y,1000)) for x,y in zip(actual,printed,strict=True)]
             for actual,printed in zip(simulated,TABLE,strict=True)]
    return dict(points=len(rates),sample={str(n):rates[str(n)] for n in (0,1500,1600,1700,1790)},
                signed=diffs,largest=max(abs(x) for row in diffs for x in row))
