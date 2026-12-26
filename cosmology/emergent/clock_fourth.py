"""Centred Thirring susceptibility. Arb enclosures, angles in radians."""
from math import factorial
from flint import acb, arb, ctx


def _check(a):
    if not 0 < a < arb.pi()/2:
        raise ValueError("the clock must have a positive rate and a localized profile")


def mechanical(a):
    _check(a)
    return (arb.pi()**2/3-a*a)/(8*a.sin()**2)


def tidal(a):
    return -mechanical(a)-a/(2*(2*a).sin())


def force(a, length=64):
    _check(a)
    z = 1/(2*length*a.sin())
    if not 0 < z < 1:
        raise ValueError("exponential gradient outside the strip of convergence")
    return arb.pi()*z*(a*z).cos()/(arb.pi()*z).sin()


def partner(a):
    """Bracket the descending root by proven opposite signs on a dyadic mesh."""
    target = tidal(a)
    lo, hi = arb(5)/4, arb(11)/8
    if not (a < lo and tidal(lo) > target > tidal(hi)):
        raise ValueError("no second root bracketed in the study interval")
    for _ in range(ctx.prec-20):
        mid = (lo+hi)/2
        value = tidal(mid)
        if value > target:
            lo = mid
        elif value < target:
            hi = mid
        else:
            raise ArithmeticError("indeterminate bisection sign")
    return lo.union(hi)


def _spatial_numerator(a, s, w):
    p = a**4/24-arb.pi()**2*a**2/12+7*arb.pi()**4/360
    dp = a*(a*a-arb.pi()**2)/6
    ddp = a*a/2-arb.pi()**2/6
    return 3*p*w-dp*s, 2*w*dp-(3*p+ddp)*s


def spatial(a):
    _check(a)
    s, w = a.sin(), a.cos()
    return -_spatial_numerator(a, s, w)[0]/(16*s**4*w)


def _log_moments(a):
    # For |theta| <= pi/2 all Li_r(-exp(i theta)), 1 <= r <= 4,
    # have derivative bounded in modulus by 2. Use a point argument
    # to avoid loss of accuracy in analytic continuation on wide boxes.
    mid = a.mid()
    center = acb(-mid.cos(), -mid.sin())
    error = arb(0, 2*a.rad())
    z = acb(-a.cos(), -a.sin())
    li = {r: center.polylog(r) + acb(error, error) for r in range(1, 5)}

    def moment(j, h):
        # Integrate y^j exp(-h y) log(1+2 w exp(-y)+exp(-2y)).
        # For h=-1 omit the nondecaying constant 2w.
        p = j+1
        tail = lambda r: li[r]-sum(z**n/n**r for n in range(1, h+1))
        if h == 0:
            value = li[p+1]
        else:
            value = (li[1]-(z if h == -1 else 0))/h**p
            value -= z**(-h)*sum(tail(r)/h**(p+1-r) for r in range(1, p+1))
        derivative = acb(0, 1)*z**(-h)*tail(p)
        return -2*factorial(j)*value.real, -2*factorial(j)*derivative.real
    return moment


def _numerators(a):
    """Regular numerators N, H, F and their derivatives, including endpoints."""
    s, w = a.sin(), a.cos()
    P = arb.pi()**2/3-a*a
    N, dN = P*w+2*a*s, (2-P)*s
    H, dH = _spatial_numerator(a, s, w)
    F = 12+40*w*w+3*w+2*w*N
    dF = -(80*w+3)*s-2*s*N+2*w*dN
    moment = _log_moments(a)
    for shift, coeffs in (
            (0, ((2*s*s, 4*s*w), (2, 0), (w*w, -2*w*s))),
            (1, ((2*w, -2*s), (4*w, -4*s)))):
        for j, (c, dc) in enumerate(coeffs):
            u, du = moment(j, shift-1)
            v, dv = moment(j, shift)
            r, dr = moment(j, shift+1)
            m = u+2*w*v+r
            F += c*m
            dF += dc*m+c*(du+2*w*dv-2*s*v+dr)
    return N, dN, H, dH, F, dF


def temporal(a):
    _check(a)
    return -_numerators(a)[4]/(64*a.sin()**6*a.cos())


def margins(a):
    """Strictly positive margins suffice for both normalized ratios to decrease."""
    N, dN, H, dH, F, dF = _numerators(a)
    s, w = a.sin(), a.cos()
    G, dG = F-4*s*s*H, dF-8*s*w*H-4*s*s*dH
    return H*(2*w*N+s*dN)-s*N*dH, G*(4*w*N+s*dN)-s*N*dG


def cover(index, count, limit=14):
    """Bisect (a/(pi/2)) intervals. Keep the first ambiguous or adverse box."""
    low = [None, None]
    passed = 0
    stack = [(index, count, 0)]
    while stack:
        i, n, depth = stack.pop()
        interval = arb.pi()/2 * (arb(i)/n).union(arb(i+1)/n)
        bounds = margins(interval)
        if all(x > 0 for x in bounds):
            passed += 1
            for j, x in enumerate(bounds):
                if low[j] is None or x.lower() < low[j]:
                    low[j] = x.lower()
        elif depth == limit or any(x < 0 for x in bounds):
            return dict(flags=["sign undecided or reversed"], passed=passed,
                        box=[i, n], interval=str(interval), bounds=list(map(str, bounds)),
                        midpoint=list(map(str, margins(interval.mid()))))
        else:
            stack.extend((2*i+j, 2*n, depth+1) for j in (0, 1))
    return dict(flags=[], passed=passed, segment=[index, count],
                lower=[x.str(12) for x in low])


def example():
    a = arb("0.60")
    b = partner(a)
    A, J = temporal(b)-temporal(a), spatial(b)-spatial(a)
    if not 0 < J < A:
        raise ArithmeticError("fourth-order signs unresolved")
    result = dict(angle=b, T1=temporal(a), T2=temporal(b), A=A, J=J,
                  ratio=J/A, slope=(J/A).sqrt(), ordinary=tidal(arb(".85"))-tidal(a))
    for label, x in (("original", arb(".85")), ("exact", b), ("printed", arb("1.29877495384")),
                     ("near", arb("1.30")), ("far", arb("1.40"))):
        result[label+"_dK"] = tidal(x)-tidal(a)
        result[label+"_dB"] = mechanical(x)-mechanical(a)
        result[label+"_dR"] = force(x)-force(a)
    result["growth_percent"] = 100*(result["printed_dR"]/result["original_dR"]-1)
    return result
