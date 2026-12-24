"""Rational bounds on the moving receiver's label count per natural log time.

Uses the speed and visibility certificates in this directory. The shift and
profile arguments are conditional on the scattering hypotheses. Python 3.10+.
"""
import json
from fractions import Fraction as Q
from pathlib import Path
import band
import speed
import visibility
from edges import down, up, exp_lower, trig

HERE = Path(__file__).parent
VERIFY = speed.v.require
FACTOR = 10**8
ETA = Q(1,50)
MISALIGNMENT = Q(1,100)


def summary(rows):
    VERIFY([(r["n"],r["i"]) for r in rows]==speed.tasks(),"panel order")
    def envelope(subset):
        return {key:(max if key.endswith("_hi") else min)(r[key] for r in subset)
                for key in subset[0] if key.endswith(("_lo","_hi"))}
    coarse,fine = envelope(rows[::2]),envelope(rows[1::2])
    flags = [r["i"] for r in rows[1::2] if not
             (r["separation_lo"]>0 and r["contrast_lo"]>ETA*FACTOR and
              r["ratio_lo"]>Q("1.8")*FACTOR and r["robust_ratio_lo"]>Q("1.7")*FACTOR)]
    return dict(scale=FACTOR,coarse=coarse,fine=fine,flags=flags)


def floor(x):
    return x*FACTOR//1


def ceil(x):
    return -floor(-x)


def positive_shift(lo,hi,kmax,g,fmax):
    # exp(-kappa*s) <= 2 sin(a) g |F'| exp[(.6-2a)/tan(a/2)].
    tangent = down(trig(lo/2,1,3)/trig(lo/2,0,4))
    inverse = up(2*trig(hi,1,4)*g*fmax*speed.v.exp((Q(".6")-2*lo)/tangent))
    if inverse>=1:
        return Q(0)
    left,right = 0,7000
    while right-left>1:
        mid = (right+left)//2
        if inverse*speed.v.exp(kmax*Q(mid,1000))<1:
            left = mid
        else:
            right = mid
    return Q(left,1000)


def separation(c,k,C,K,s,S):
    # Test x=(12+-u)-s. A smaller slope ratio misses on the inner
    # edge at x1, a larger one misses on the outer edge at x2.
    candidates = []
    for u in (Q(3),Q("2.8"),Q("3.2"),Q("2.6"),Q("3.4"),Q("2.4")):
        d = min(Q("1.1"),Q(((2*u*s/(12-s))*1000)//1-1,1000))
        if not (0<d and S<12-u-d):
            continue
        margin = 2*s*(2*u+d)-24*d
        VERIFY(margin>0,"cross orientation")
        # |f'(x)| >= c*k*sech(K*x)^2/(1+C^2). At the remote edge
        # on either side the distance is at least 24-u-d.
        # This argument extends beyond the short exponential used for D.
        upper = up(speed.v.exp(2*K*u))
        lower = exp_lower(2*K*(u+d))
        diff = down((lower-1)/(lower+1)-(upper-1)/(upper+1))
        edge = down(c*k*diff/(K*(1+C*C)))
        loss = up(4*C*K*d/exp_lower(2*k*(24-u-d)))
        candidates.append((down(Q(5,3)*(edge-loss)),margin,u,d))
    return max(candidates,default=(Q(0),)*4)


def bound(panel,matched):
    cell = speed.disc(panel)
    VERIFY(cell["margin"]>0 and (cell["i"],cell["n"])==(matched["i"],matched["n"]),"root")
    # Prove that the supplied norming and shift bounds belong to this panel.
    VERIFY(visibility.bound(panel)==matched,"visibility data")
    c,k = band.optical(cell,False)
    C,K = band.optical(cell,True)
    lo,hi = band.point(cell,-1)[0],band.point(cell,1)[0]
    g = Q(matched["gamma_factor"],10**6)
    S = Q(matched["abs_shift"],10**6)
    s = positive_shift(lo,hi,K,g,Q(matched["derivative_hi"],10**6))
    VERIFY(0<=s<=S<7,"shift enclosure")
    drop,margin,u,d = separation(c,k,C,K,s,S)
    # A centred drop over length D costs strictly more than ETA.
    _,D = band.resolution(cell)
    P = up(Q(5,3)*C*K)
    VERIFY(0<D<=1 and ETA>2*P*MISALIGNMENT,"profile parameters")
    def lower(L):
        # atanh(z)<=z/(1-z^2)
        return down(L/D-D/(4*L))
    def upper(L):
        # max (L+x)/(1+k^2*x^2)
        return up(P*(L+speed.v.root(L*L+1/(k*k))[1])/2)
    single_lo = lower(Q(12))
    single_hi = up(upper(Q(12))/ETA)
    robust = up(upper(Q(12))/(ETA-2*MISALIGNMENT*P))
    # Both the sum of reciprocals in the lower correction and the
    # sum of the two square roots in the upper bound increase with |s|.
    both_lo = lower(12-S)+lower(12+S)
    both_hi = up((upper(12-S)+upper(12+S))/ETA)
    VERIFY(0<single_lo<=single_hi and 0<both_lo<=both_hi,"coefficient bracket")
    return dict(i=cell["i"],n=cell["n"],shift_lo=floor(s),shift_hi=ceil(S),
                separation_lo=floor(margin),contrast_lo=floor(drop),
                u=floor(u),d=floor(d),aligned_lo=floor(single_lo),aligned_hi=ceil(single_hi),
                origin_lo=floor(both_lo),origin_hi=ceil(both_hi),
                ratio_lo=floor(both_lo/single_hi),ratio_hi=ceil(both_hi/single_lo),
                robust_hi=ceil(robust),robust_ratio_lo=floor(both_lo/robust))


def inputs():
    panels = json.loads((HERE/"data/speed.json").read_text())
    certificates = json.loads((HERE/"data/matched.json").read_text())["cells"]
    return panels,certificates


if __name__=="__main__":
    panels,cells = inputs()
    VERIFY(visibility.audit(panels,cells)["passed"],"visibility")
    result = summary([bound(p,c) for p,c in zip(panels,cells,strict=True)])
    print(json.dumps(result,indent=2))
    VERIFY(not result["flags"],"dilation")
