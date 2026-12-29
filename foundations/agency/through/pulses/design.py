"""Choose positive delays with certified minimax error brackets."""
from fractions import Fraction as F
from math import comb, lcm


def enclose(a, times, weights, depth=16):
    """Polynomial range by exact Bernstein coefficients on [a,1].

    For z=a+(1-a)x, expand in x and elevate each monomial to degree n.
    Split only cells whose coefficients extend beyond both endpoint values
    or beyond one of them. Integer numerators share one denominator per cell.
    """
    n = max(times)
    power = [sum(w*comb(k,j)*a**(k-j)*(1-a)**j
                 for k,w in zip(times,weights,strict=True) if k>=j) for j in range(n+1)]
    b = [sum(power[j]*F(comb(i,j),comb(n,j)) for j in range(i+1)) for i in range(n+1)]
    unit = lcm(*(v.denominator for v in b))

    def visit(row, scale, d):
        lo,hi = min(row),max(row)
        if not d or (lo in (row[0],row[-1]) and hi in (row[0],row[-1])):
            return F(lo,scale),F(hi,scale)
        left,right = [],[]
        for level in range(n+1):
            left.append(row[0]<<(n-level))
            right.append(row[-1]<<(n-level))
            row = [x+y for x,y in zip(row,row[1:])]
        l,h = visit(left,scale<<n,d-1)
        v,w = visit(right[::-1],scale<<n,d-1)
        return min(l,v),max(h,w)
    return visit([int(v*unit) for v in b],unit,depth)


def moments(mu, times):
    return [sum((mass*z**k for z,mass in mu.items()),F(0)) for k in times]


def certify(times,a,eta,pair,weights):
    for mu in pair:
        if sum(mu.values())>1 or any(mass<0 or not a<=z<=1 for z,mass in mu.items()):
            raise ValueError("outside positive mixture")
    x,y = [moments(mu,times) for mu in pair]
    if any(abs(u-v)>2*eta for u,v in zip(x,y)):
        raise ValueError("distinguishable")
    low = abs(sum(pair[0].values(),F(0))-sum(pair[1].values(),F(0)))/2
    l,u = enclose(a,times,weights)
    lo,hi = min(0,1-u),max(0,1-l)
    high = (hi-lo)/2+eta*sum(map(abs,weights))
    if high<low:
        raise ArithmeticError("inconsistent certificates")
    return dict(times=list(times),lower=str(low),upper=str(high),
                pair=[{str(z):str(mass) for z,mass in mu.items()} for mu in pair],
                weights=list(map(str,weights)),offset=str((lo+hi)/2))


def fit(times,a=F(1,4),eta=F(1,1000),grid=2048):
    """Search numerically. A grid restriction is used only for the lower bound."""
    import numpy as np
    from scipy.optimize import linprog
    if not (0<a<1 and eta>0 and times and min(times)>0):
        raise ValueError("positive rates, errors and delays required")
    z = np.linspace(float(a),1.,grid+1)
    diff = np.array([np.r_[z**k,-z**k] for k in times])
    mask = np.r_[np.ones_like(z),np.zeros_like(z)]
    rows = np.vstack([mask,1-mask,diff,-diff])
    result = linprog(1-2*mask,A_ub=rows,b_ub=[1,1]+[float(2*eta)]*(2*len(times)),
                     method="highs-ds",options={"primal_feasibility_tolerance":1e-9,
                                               "dual_feasibility_tolerance":1e-9})
    if not result.success:
        raise ArithmeticError(result.message)
    pair = [{a+(1-a)*F(i,grid):F(float(v)) for i,v in enumerate(side) if v>0}
            for side in np.split(result.x,2)]
    x,y = [moments(mu,times) for mu in pair]
    scale = max(F(1),*(sum(mu.values()) for mu in pair),*(abs(u-v)/(2*eta) for u,v in zip(x,y)))
    pair = [{z:v/scale for z,v in mu.items()} for mu in pair]
    plus,minus = np.split(-result.ineqlin.marginals[2:],2)
    weights = [F(float(w)) for w in plus-minus]
    return certify(times,a,eta,pair,weights)
