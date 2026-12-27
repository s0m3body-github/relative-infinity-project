"""Check the legacy floating information fields against exact frequencies."""
from decimal import Decimal as D, localcontext
from fractions import Fraction as F
import math


def compare(old, now):
    left, right = old["info"], now["info"]
    flags = dict(old, info=None) != dict(now, info=None) or left.keys() != right.keys()
    details = {}
    for key in left.keys() & right.keys():
        a, b = left[key], right[key]
        if a != b:
            details[key] = [a, b, b-a]
        if not math.isfinite(b-a) or abs(b-a)>1e-12:
            flags = True
    return flags, details


def check(old, now):
    """The mixture marginalizes to a balanced binary symmetric channel."""
    p = F(old["success"])
    with localcontext() as ctx:
        ctx.prec = 60
        x = D(p.numerator)/D(p.denominator)
        ref = 1+sum(y*y.ln() for y in (x,1-x) if y)/D(2).ln()
        deviations = [float(abs(D(row["info"]["answer"])-ref)) for row in (old,now)]
        zeros = [abs(row["info"]["word_given_orientation"]) for row in (old,now)]
        return dict(reference=str(ref),residuals=deviations,zero=zeros,
                    worst=max(deviations+zeros))


def final(words):
    positive = sum((int(w)>>11)&1 for w in words)
    total = len(words)
    return F(2*positive*(total-positive),total**2)
