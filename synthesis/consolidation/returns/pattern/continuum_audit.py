"""Audit the constants and transport the witnesses using exact rational inequalities."""
import json
from fractions import Fraction as F
from math import factorial, isqrt
from pathlib import Path
from rip_queue.data import sha
from rip_queue.science import evidence, verdict
from .verify_bits import verify

HERE = Path(__file__).parent
ROWS = ((1388081,1290068,-482534), (737553,725279,-131989),
        (497592,493961,-59638), (375268,373743,-33690), (455047,-162969,183185))
TIMES = ("200", "400", "600", "800", "displaced200")
DELTA = F(".002")


def require(ok, name):
    if not ok:
        raise ArithmeticError(name)


def root(x):
    # Return rational lower and upper bounds without a floating-point square root.
    scale = 10**16
    i = isqrt(x.numerator*scale**2//x.denominator)
    return F(i,scale), F(i+1,scale)


def exponential_upper(x):
    term = total = F(1)
    for k in range(1, 21):
        term *= x/k
        total += term
    return total+term*x/(21-x)


def budget():
    out = {}
    def check(key, x, cap):
        require(x < F(cap), key)
        out[key] = dict(bound=float(x), cap=float(F(cap)))
        return F(cap)
    # e > 2.718 by its positive series. pi > 3.141 gives 256 pi > 804.
    e = F("2.718")
    require(sum(F(1,factorial(i)) for i in range(8)) > e, "e")
    inverse = check("exp4over3", exponential_upper(F(4,3)), "3.8")/2
    ratio = root(F(8))[1]*inverse
    m4, m5, m6 = ((j/e)**j for j in (4,5,6))
    d2 = check("second", ratio*m4/4, 7)
    d3 = check("third", ratio*(3*m4+4*m5+m6)/8, 160)
    density = check("density", 2*d3+6*root(d2)[1]*d2, 432)
    quad = check("simpson", F(2,81)*density/256**3, "6.4e-7")
    # Odd tail from 3 bounded by its first term plus the decreasing integral.
    odd = 1+F(1,3**6)+F(1,10*3**5)
    alias = check("alias", 2*root(2*odd)[1]*d3/804**3, "9.3e-7")
    u = F(1, 2**53)
    x = F(5,8)
    poly = check("exp_remainder", x**19/factorial(19), "2e-21")
    cut = check("discard", (1/e)**40*2, "1e-17")
    err = 60*u*exponential_upper(x)+2*u+poly
    # Squaring an approximation of an exact value in [0,1].
    for _ in range(6):
        err = 2*err+err**2+u*(1+err)**2
    bump = check("bump", err+cut, "2e-12")
    inp = check("initial", ratio*bump, "3e-11")
    z = F("3.142")
    tail = check("cis_remainder", z**26/factorial(26), "3e-14")
    trig = tail+80*u*exponential_upper(z)/(1-80*u)
    twiddle = check("twiddle", 2*trig+F("1e-14"), "2e-12")
    phase = 20*u*645000
    mult = check("multiplier", 3*(phase+trig)+F("1e-13")+10*u, "1e-8")
    butterfly = check("butterfly", twiddle+50*u*(1+twiddle), "3e-12")
    transform = (1+butterfly)**19-1
    norm = F("1.0001")
    require(1+alias/2 < norm, "folded initial norm")
    forward = inp+2*(norm+inp)*transform+20*u
    product = forward+(norm+forward)*(mult+50*u)
    field = check("arithmetic", product+(norm+product)*transform, "1e-7")
    err = alias+field
    num = check("numerator", quad+F(4,3)*(2*norm+err)*err, "3.40e-6")
    den = check("denominator", quad+F(4,3)*(2*norm+field)*field, "9.1e-7")
    sums = check("sums", 20000*u/(1-20000*u), "1e-10")
    reading = check("reading_pp", 100*(num+den+sums*(1+num))/(1-den), ".0005")
    # Include reconstruction roundoff and conversion to the five-decimal table.
    check("uniform_pp", reading*(1+root(F(5))[1])+F(".00003")+1000*u, DELTA)
    return out


def pair_bounds(row, direction, allowance):
    _, a, b = row
    x, y = direction
    lo, hi = root((a*x+b*y)**2/(x*x+y*y))
    lower, upper = max(F(0),lo-allowance), hi+allowance
    require(upper <= 1 or lower > 1, "undecided pair")
    return dict(nominal=float(lo), lower=float(lower), upper=float(upper),
                bits=int(lower>1))


def evaluate():
    data = json.loads((HERE/"continuum-replay.json").read_text())
    for name,key in (("continuum_check.py","source"), ("circle-margin.json","witness"),
                     ("phase_continuum.zip","archive")):
        require(sha(HERE/name)==data[key], name)
    archive = json.loads((HERE/"circle-margin.json").read_text())
    coeff = [[F(x) for x in row] for row in archive["coefficients"]]
    refined = [[F(x,100000) for x in row] for row in ROWS]
    checks = verify()["results"]
    out = {}
    p = (F(35033313), F(93662516))
    _, a0, b0 = refined[0]
    _, orig_a, orig_b = coeff[0]
    require(a0*a0+b0*b0>13**2, "nonzero reference")
    for j,(key,row,measured) in enumerate(zip(TIMES,refined,data["rows"],strict=True)):
        rounding = sum(abs(F.from_float(x)-y) for x,y in zip(measured,row,strict=True))
        require(rounding<F(".00003"), "rounding")
        _, a, b = row
        lo, hi = root(a*a+b*b)
        # Uniform harmonic error delta bounds the Euclidean change in (a,b)
        # by delta. Normalizing the first response changes it by <= 2 delta/13.
        directions = {"fixed":(p, DELTA), "archived":((-orig_b,orig_a),DELTA),
                      "exact_perpendicular":((-b0,a0), DELTA+2*DELTA*hi/13)}
        pairs = {tag:pair_bounds(row,d,r) for tag,(d,r) in directions.items()}
        result = dict(table_rounding=float(rounding), pairs=pairs)
        if j<4:
            diff = sum(abs(x-y) for x,y in zip(coeff[j],row,strict=True))
            require(diff+DELTA<F(".0044")<F(archive["delta"]), "witness budget")
            k = checks[key]["single_classes"]
            require(lo-DELTA>k-1 and hi+DELTA<=k, "scalar count")
            result.update(table_gap=float(diff),total=float(diff+DELTA),scalar=k,
                          single_bits=(k-1).bit_length(),history=checks[key])
        out[key] = result
    for tag in directions:
        require([out[key]["pairs"][tag]["bits"] for key in TIMES]==[0,1,1,0,1], tag)
    return dict(assumptions="continuum_note.md and stated binary64 operation bounds",
                budget=budget(), readings=out, source=data["source"], witness=data["witness"])


if __name__ == "__main__":
    evidence("reading", evaluate())
    verdict("diagnostic")
