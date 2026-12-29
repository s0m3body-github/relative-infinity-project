"""Calibrated interval comparisons. Fixed physical inputs, no parameter fitting."""
from collections import Counter
from math import log, log10, pi, sqrt
from .overlap import at,bounds,lower

PUPIL = {"S1":44.6,"S2":56.4,"S3":32.5,"S4":53.2,"S5":49.5}


def nwatts(subject,v):
    # Polynomial coefficients from the instrument calibration shipped with the data.
    coefficients = (7.550453e-5,1.684782e-2,-.5559778,13.14226,-.01601615)
    if subject=="S3":
        coefficients = (.008879,-.0127,-.09686,.9708,1.12)
        v = log10(v)
    if subject=="S4":
        coefficients = (-.0009191643,.03496541,-.641268,12.36147,-.1406973)
    y = 0.
    for c in coefficients:
        y = y*v+c
    return 10**y if subject=="S3" else y


def spectral():
    # Expected activations per corneal photon. Spot area cancels.
    x = (sqrt(3.4**2+4*.035*(18-.1))-3.4)/.07
    density = (98*x-24*x*x+2.4*x**3-.09*x**4)*1000
    area = pi*(1+.027*x)**2*(1-10**(-.019*42))*.67*1e-6
    return .45*density*area


def scales(subject,volts,dark):
    if dark:
        return 0.,0.
    power = nwatts(subject,volts)*1e-9*10**(-5.95)
    photon = 6.62607015e-34*299792458/(500e-9)
    cornea = power/photon/100*PUPIL[subject]*.02
    return cornea*spectral(),cornea


def tally(pairs):
    counts = Counter(pairs)
    if not all(i in (1,2) and y in (49,50) for i,y in counts):
        raise ValueError("unknown label or key")
    a,b,c,d = [counts[i,k] for i in (1,2) for k in (49,50)]
    m,n = a+b,c+d
    gap = (a*d-b*c)/(m*n) if m*n else None
    return dict(first=m,second=n,gap=gap,balanced=(1+gap)/2 if gap is not None else None,
                raw=(a+d)/(m+n) if m+n else None,
                bias=(a/m+c/n-1)/2 if m*n else None)


def limits(d,m,n,family):
    # For differences of two independent sample proportions.
    if d is None:
        return 0.
    return max(0.,abs(d)-sqrt(.5*(1/m+1/n)*log(2*family/.05)))


def design(high,low,d,curves=None):
    if not d:
        return [0.]*4
    h,r = curves or bounds(high,low)
    v = h[-1][0]
    if d>v:
        return None
    return [at(h,d),at(r,d),*lower(d,v)]


def score(row,family):
    m,n,s = row["first"],row["second"],row["session_pairs"]
    d = abs(row["gap"] or 0.)
    trial = limits(row["gap"],m,n,family)
    # Each complete file contributes one difference in [-1,1].
    session = limits(row["session"],s/2,s/2,family)
    shifted = limits(row["adjacent"]["gap"],row["adjacent"]["first"],row["adjacent"]["second"],family)
    row.update(lower=trial,file_lower=session,adjacent_lower=shifted)
    levels = {}
    for key,scale in (("retina",1.),("half",.5),("double",2.),("cornea",1/spectral())):
        x,y = row["high"]*scale,row["low"]*scale
        l = bounds(x,y)
        levels[key] = dict(max_gap=l[0][-1][0],point=design(x,y,d,l),
                           trial=design(x,y,trial,l),by_file=design(x,y,session,l))
    row["estimates"] = levels
    return row
