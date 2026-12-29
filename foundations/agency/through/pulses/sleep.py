"""Apply the earlier sign forecast to EDF voltages with explicit report codes."""
from fractions import Fraction as F
from math import comb, gcd
from statistics import median, mean

from ..audit import heldout
from ..screen import signs, evaluate_pair, compare_pairs

DE = "conscious_experience"
WHITE = "experience_without_recall"
NE = "no_experience"
UNKNOWN = "unknown"


def slope(info):
    lo,hi,a,b = map(F,info)
    if not (hi>lo and b>a):
        raise ValueError("invalid physical calibration")
    return (hi-lo)/(b-a)


def lead(a,b,sa,sb,n):
    # Shared offsets cancel between consecutive block means. Use the exact
    # scale ratio so even equal means have an unambiguous sign.
    x,y = sa.numerator*sb.denominator, sb.numerator*sa.denominator
    x,y = x//gcd(x,y),y//gcd(x,y)
    halves = []
    for t in (0,5000):
        left,right = a[t:t+5000], b[t:t+5000]
        u,v = [x*z for z in left],[y*z for z in right]
        if (max(map(abs,u))+max(map(abs,v)))*n>=2**53:
            raise ValueError("exact summation range")
        obs = signs(u,v,n)
        # Reconstruct independently in physical units from the raw counts.
        steps = []
        for j in range(n,5000,n):
            diff = sa*(sum(left[j:j+n])-sum(left[j-n:j]))-sb*(sum(right[j:j+n])-sum(right[j-n:j]))
            steps.append(int(diff>0))
        if tuple(steps)!=obs:
            raise ArithmeticError("physical signs")
        halves.append(obs)
    return halves


def score(chans,meta):
    if any(len(c)!=10000 for c in chans):
        raise ValueError("truncated")
    if any(max(c)==min(c) for c in chans):
        return None,0.
    scales = list(map(slope,meta))
    result,err = {},0.
    for name,n in (("main",10), ("coarse",20), ("reverse",10)):
        c = [z[::-1] for z in chans] if name=="reverse" else chans
        front,back = [lead(c[j],c[j+1],scales[j],scales[j+1],n) for j in (0,2)]
        if any(len(set(h[0]+h[1]))<2 for h in (front,back)):
            return None,0.
        row = evaluate_pair(front,back)
        result[name] = row["score"]
        if name=="main":
            result["entropy"] = row["entropy"]
        for target,other,key in ((front,back,"pf"),(back,front,"fp")):
            plain = heldout(target,other,0)
            shifted = heldout(target,other,1)
            err = max(err,abs(plain-row[key]),abs(plain-shifted-row["adjusted_"+key]))
    return result,err


def median_set(d):
    """Distribution-free paired median interval by binomial inversion."""
    d = sorted(d)
    m = len(d)
    tail = 0
    answer = None
    for i in range(m//2):
        tail += comb(m,i)
        if 40*tail>2**m:
            break
        answer = dict(bounds=[d[i],d[-1-i]],coverage=1-2*tail/2**m)
    return answer


def contrast(rows, high, low):
    a,b,pairs = [],[],[]
    for person in rows:
        up = [x for label,x in person if label in high]
        down = [x for label,x in person if label in low]
        a.extend(up)
        b.extend(down)
        if up and down:
            pairs.append(mean(up)-mean(down))
    concordant = sum((x>y)+.5*(x==y) for x in a for y in b)
    leave = [median(pairs[:i]+pairs[i+1:]) for i in range(len(pairs))] if len(pairs)>1 else []
    return dict(high=len(a),low=len(b),auc=concordant/(len(a)*len(b)) if a and b else None,
                deletion=[min(leave),max(leave)] if leave else None,
                median_interval=median_set(pairs), **compare_pairs(pairs))
