"""Relative-infinity toolkit v0.4: practical finite Curie–Weiss certificates.

Inputs: N (positive finite integer), rational threshold 0<a<=1,
        rational probability width epsilon>0.
Output: two rational endpoints containing all subsequent finite refinements
        of the zero-field critical Curie–Weiss tail probability.

Uses only integer arithmetic and finite loops. Exponential polynomial
truncation is accompanied by a rational finite-tail certificate, and
fixed-point powers are rounded outward. This is NOT a proof of physical
observational equivalence or an infinity-free derivation of all classical
thermodynamic-limit assertions.
"""
from fractions import Fraction
from math import comb


def exponential_rational_interval(x, requested_width):
    x, requested_width = Fraction(x), Fraction(requested_width)
    if x < 0 or requested_width <= 0:
        raise ValueError('x >= 0 and requested_width > 0 required')
    n=0
    term=total=Fraction(1)
    while True:
        if n+2>x:
            next_term=term*x/(n+1)
            residual=next_term/(1-x/(n+2))
            if residual<=requested_width:
                return n,total,total+residual
        n+=1
        term=term*x/n
        total+=term


def floor_frac_times_integer(v, unit):
    return v.numerator*unit//v.denominator


def ceil_frac_times_integer(v, unit):
    a=v.numerator*unit
    return (a+v.denominator-1)//v.denominator


def pow_fixed_interval(low,high,exponent,unit):
    """If low/unit<=q<=high/unit, enclose unit*q**exponent."""
    outlow=outhigh=unit
    while exponent:
        if exponent&1:
            outlow=outlow*low//unit
            outhigh=(outhigh*high+unit-1)//unit
        exponent//=2
        if exponent:
            low=low*low//unit
            high=(high*high+unit-1)//unit
    return outlow,outhigh


def probability_fixed_interval(N,a,qlo,qhi,unit):
    """All bounds via rational q brackets and integer outward rounding."""
    low=floor_frac_times_integer(qlo,unit)
    high=ceil_frac_times_integer(qhi,unit)
    if low<unit or high<low:
        raise AssertionError('critical q must be >= 1')
    zlo=zhi=alo=ahi=0
    for k in range(N+1):
        s=2*k-N
        powlo,powhi=pow_fixed_interval(low,high,s*s,unit)
        multiplicity=comb(N,k)
        zlo+=multiplicity*powlo
        zhi+=multiplicity*powhi
        if abs(s)*a.denominator>=a.numerator*N:
            alo+=multiplicity*powlo
            ahi+=multiplicity*powhi
    plo=Fraction(alo,zhi)
    phi=min(Fraction(1),Fraction(ahi,zlo))
    return plo,phi


def critical_magnet_certificate(N,threshold,epsilon):
    if not isinstance(N,int) or N<1:
        raise ValueError('N must be a positive integer')
    a,eps=Fraction(threshold),Fraction(epsilon)
    if not (0<a<=1) or eps<=0:
        raise ValueError('threshold in (0,1], epsilon>0 required')
    # q error is guaranteed to contribute much less than eps to
    # probability width via a finite binomial inequality.
    max_q_width=eps/(10*N*N*(1+eps))
    m,qlo,qhi=exponential_rational_interval(Fraction(1,2*N),max_q_width)
    unit=10**8
    while True:
        plo,phi=probability_fixed_interval(N,a,qlo,qhi,unit)
        if phi-plo<=eps:
            return dict(spins=N,threshold=a,epsilon=eps,
                        polynomial_order=m, decimal_scale=len(str(unit))-1,
                        q_low=qlo,q_high=qhi,
                        probability_low=plo,probability_high=phi,
                        probability_width=phi-plo)
        unit*=100


def repeated_trial_upper(certificate,trials):
    if not isinstance(trials,int) or trials<1:
        raise ValueError('trials must be positive integer')
    return min(Fraction(1),trials*certificate['probability_high'])

if __name__=='__main__':
    for N in (4,8,16,32,64,128,144,160,176):
        result=critical_magnet_certificate(N,Fraction(3,4),Fraction(1,10**7))
        print(f'N={N:3d} | P(|m|>=3/4) in '
              f'[{float(result["probability_low"]):.12g},'
              f' {float(result["probability_high"]):.12g}] '
              f'| m={result["polynomial_order"]} '
              f'| fixed digits={result["decimal_scale"]} '
              f'| 10-trial union bound={float(repeated_trial_upper(result,10)):.9g}')
    print('All certified widths satisfy the requested tolerance.')
