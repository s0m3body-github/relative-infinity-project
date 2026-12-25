#!/usr/bin/env python3
"""Snapshot check for a 353-gain Hamiltonian calibration bank.

Run with Python 3.9 or later. No third-party packages, network or input files.
All decisions use integers or fractions. Floats are used only for display.
Additional checks for the 25 December 2026 draft of How Much Calibration
Information Can Waiting Replace? This script does not use the review kit.
The full-history results also use analytic bounds in the companion note.

The 352 velocity readings come from one common sample. Each has an independent
closed error interval of radius 1/10. Each midpoint may be offset independently
by up to 5e-6 in GAIN units and is then fixed. Velocity and elapsed time are
measured from the actual contact entry. No extra sample or arrival time is read.

Main references in github.com/s0m3body-github/relative-infinity-project
synthesis/consolidation/world/relational/observer/
    cost-time.md, cost-early.md and cost-math.md.
The interval scheme below implements the reduced equations from the notes.
Its analytic premises include the monotonicity of the velocity in sampled
gain at each fixed time and threshold. See the accompanying note.
"""
from fractions import Fraction as R
from functools import lru_cache
from math import gcd, isqrt

D = 10**94
ONE = (D, D)
ZERO = (0, 0)
HALVINGS = 50
RHO = R(5, 10**6)
GAP = D // 5  # two error radii


def require(cond, label):
    if not cond:
        raise ArithmeticError(label)


def ceildiv(n, d):
    return -((-n) // d)


def box(x):
    return x.numerator * D // x.denominator, ceildiv(x.numerator * D, x.denominator)


def sub(x, y):
    return x[0] - y[1], x[1] - y[0]


def add(x, y):
    return x[0] + y[0], x[1] + y[1]


def mul(x, y):
    require(min(x[0], y[0]) >= 0, 'nonnegative multiplication required')
    return x[0]*y[0] // D, ceildiv(x[1]*y[1], D)


def scale(x, a, b=1):
    require(a >= 0 and b > 0, 'scale')
    return x[0]*a // b, ceildiv(x[1]*a, b)


def divide(x, y):
    require(x[0] >= 0 and y[0] > 0, 'positive denominator required')
    return x[0]*D // y[1], ceildiv(x[1]*D, y[0])


def atan_inv(n):
    # Alternating sums with 80 and 81 terms enclose arctan(1/n).
    lo = sum(R((-1)**j, (2*j+1)*n**(2*j+1)) for j in range(80))
    return box(lo)[0], box(lo + R(1, 161*n**161))[1]


PI = sub(scale(atan_inv(5), 16), scale(atan_inv(239), 4))
ROOT = isqrt(2*D*D // 3)
SCALE_V = 2*ROOT, 2*(ROOT+1)


@lru_cache(None)
def sine(g):
    x = mul(scale(PI, 1, 6), box(g))
    require(0 < x[0] <= x[1] < D, 'sine domain')
    square = mul(x, x)
    term = total = x
    # Degree 65 is the upper partial sum and degree 67 is the lower.
    for j in range(1, 34):
        term = scale(mul(term, square), 1, (2*j)*(2*j+1))
        prev = total
        total = sub(total, term) if j % 2 else add(total, term)
    return total[0], prev[1]


@lru_cache(None)
def read(s, g, T):
    """Return a velocity enclosure and a flag proving the encounter has ended."""
    if T == 0:
        return ZERO, False
    require(s != g, 'exact critical orbit needs a separate branch')
    speed = mul(SCALE_V, sine(g))
    ratio = divide(sine(s), sine(g))
    m = mul(ratio, ratio)
    require(0 < m[0] <= m[1] < 2*D and speed[1] < D, 'range')
    u = scale(mul(PI, speed), T, 2)
    h = scale(u, 1, 1 << HALVINGS)
    require(0 < h[0] <= h[1] < D//10, 'initial interval')
    # sn(h|m) lies in [h-h^3,h]. Use y=sn^2 and double time.
    cubed = mul(h, mul(h, h))
    sn = h[0] - cubed[1], h[1]
    y = mul(sn, sn)
    for j in range(HALVINGS):
        my = mul(m, y)
        myy = mul(my, y)
        den = sub(ONE, myy)
        if j == HALVINGS-1:
            # At the last doubling, v_probe = v (1-dn(2u))/2.
            return mul(speed, divide(mul(my, sub(ONE, y)), den)), False
        # The first half-encounter ends where cn=0 for passage, dn=0
        # for reflection. At least one more doubling then ensures exit.
        test = sub(add(ONE, myy), scale(y if s < g else my, 2))
        require(den[0] > 0, 'Jacobi denominator')
        if test[1] < 0:
            return (ZERO if s < g else speed), True
        require(test[0] > 0, 'half-encounter not resolved')
        top = scale(mul(y, mul(sub(ONE, y), sub(ONE, my))), 4)
        y = divide(top, mul(den, den))
    raise ArithmeticError('unreachable')


W = sorted(R(18*p, q) for q in range(1, 1025)
           for p in range((99*q + 1799)//1800, 101*q//1800 + 1)
           if gcd(p, q) == 1)
K = len(W)
DELTA = min(b-a for a, b in zip(W, W[1:])) / 4
G = [(a+b)/2 for a, b in zip(W, W[1:])]
require(K == 353 and W[172:175] == [R(972,973), R(990,991), R(1008,1009)], 'catalogue')
require(DELTA == R(18, 4*999919), 'minimum gap')


def bit(r, n):
    # Check the whole published beta bracket in degrees.
    x = (20*n*W[r] - 4) % 360
    d = min(x, 360-x)
    if d < R(1041070, 100000):
        return 1
    require(d > R(1041078, 100000), 'unresolved launch boundary')
    return 0


def margin(a, b, low, high, T):
    """Lower bound on the gap between a lower and a higher class.

    F(u,m) = velocity/speed is increasing in m at fixed u, with
    |dF/du| <= m/4 < 1/2. For increasing g, m decreases, and the changes
    in speed and lambda are at most dg and 2 dg. The two errors for
    bracketing the actual threshold separately are each <= (1+T) dg.
    The bounds also allow different devices within the given interval.
    """
    require(a < b and low <= high, 'interval order')
    return (read(b, high, T)[0][0] - read(a, low, T)[0][1]
            - box(2*(T+1)*(high-low))[1])


def fixed_example():
    print('Exact sample tolerance (ppm)', float(DELTA*10**6))
    # Array index i labels the cut after rank i, station i+1 in the paper.
    actual = G[:]
    actual[172] -= RHO
    actual[173] += RHO
    samples = [W[172]+DELTA, W[173], W[174]-DELTA]
    words = [tuple(bit(i,n) for n in (1262, 1280)) for i in range(172, 175)]
    require(words == [(1,1),(0,1),(0,0)], 'future stops')
    print('Bits at stops 1262 and 1280', words)
    for T in (10, 12, 14, 20):
        print('Time', T, '   rank       station 173      station 174')
        for r,s in enumerate(samples, 172):
            vals = [read(s, actual[i], T)[0] for i in (172,173)]
            require(all(h-l < D//10**11 for l,h in vals), 'display precision')
            print('             %3d      %15.9f    %15.9f' %
                  (r, *[(a+b)/(2*D) for a,b in vals]))
    early = min(margin(W[i]+DELTA, W[i+1]-DELTA, g, g, 10)
                for i,g in enumerate(actual))
    require(early > box(R(26227,100000))[1], 'fixed early gap')
    print('T=10 fixed bank, smallest adjacent own-probe gap exceeds 0.26227')
    # By T=14 all three samples have exited on the same side of each
    # threshold. Free continuation then gives exact equality forever.
    for g in actual:
        require(g < samples[0] or g > samples[-1], 'intervening threshold')
        require(all(read(s,g,14)[1] for s in samples), 'late contact unfinished')
    print('T>=14 fixed bank, three complete 352-velocity vectors coincide exactly')


def characterized_bank():
    # A different decoder may be used for each fixed manufactured bank.
    # Split the allowed offsets into 8 cells, bounding each whole cell.
    for T,minimum in [(10,R(2338,10000)), (12,R(20243,100000))]:
        worst = D
        for i,g in enumerate(G):
            for j in range(8):
                low = g-RHO+2*RHO*R(j,8)
                high = low+RHO/4
                worst = min(worst, margin(W[i]+DELTA, W[i+1]-DELTA, low, high, T))
        require(worst > box(minimum)[1], 'known bank bound')
        print('T=%d all characterized banks, guaranteed adjacent gap exceeds %.5f'
              % (T,float(minimum)),flush=True)


def unknown_bank():
    # A rank modulo k message suffices whenever ranks k apart separate.
    # Monotonicity then separates all pairs farther apart.
    for T,k,lower in [(10,2,R(3846,10000)), (12,2,R(3347,10000)),
                      (14,3,R(80,100)), (20,3,R(80,100))]:
        smallest = min(max(margin(W[i]+DELTA, W[i+k]-DELTA,
                                  G[j]-RHO, G[j]+RHO, T)
                           for j in range(i,i+k))
                       for i in range(K-k))
        require(smallest > box(lower)[1] > GAP, 'rank residue upper bound')
        print('T=%d rank modulo %d suffices, separating gap exceeds %.4f'
              % (T,k,float(lower)),flush=True)


def device_label():
    # At time 12, no message from the gain helper is allowed. Instead
    # supply a fixed label of the bank alone, independent of the trial.
    # Offsets for the 32 adverse devices, in tenths of a gain ppm.
    special = {171:50, 172:48, 173:45, 176:45, 177:49}
    minimum = D
    for i,g in enumerate(G):
        # A sign taken from an offset survey with 2.5 ppm maximum error.
        # Either sign is permitted in the central band.
        cells = [(g-RHO,g+RHO/2), (g-RHO/2,g+RHO)] if i in special else [(g-RHO,g+RHO)]
        for lo,hi in cells:
            minimum = min(minimum,margin(W[i]+DELTA,W[i+1]-DELTA,lo,hi,12))
    require(minimum > box(R(20118,100000))[1], '5-bit device tag')
    print('T=12 five signs with survey uncertainty 2.5 ppm, gap exceeds 0.20118')
    # |V'| <= pi A(s)/2 <= pi*0.84**2/8 < 0.28. Bound
    # +/-0.002 read-time jitter and +/-0.1 velocity error per hypothesis.
    require(R(PI[1], D)*R(84,100)**2/8 < R(28,100), 'force')
    require(minimum > box(R(1,5)+2*R(28,100)*R(2,1000))[1], 'jitter')
    # Any two sign patterns differ at some station i+1. Orient the
    # patterns so the first offset there is negative. Lower rank i on
    # this device vs higher i+1 on the other. Bound every coordinate
    # even allowing all four combinations at other changed stations.
    for i in special:
        a,b = W[i]+DELTA,W[i+1]-DELTA
        distance = 0
        for j,g in enumerate(G):
            e = R(special.get(j,0),10**7)
            choices = [(-e,e)] if j==i else [(p,q) for p in {-e,e} for q in {-e,e}]
            for p,q in choices:
                x,y = read(a,g+p,12)[0],read(b,g+q,12)[0]
                distance = max(distance, x[1]-y[0], y[1]-x[0])
        require(distance < box(R(16172,100000))[0] < GAP, 'device clique')
        print('T=12 switch station %d, worst vector distance %.9f'
              % (i+1, distance/D))
    print('All 32 possible labels are necessary')


def survey_limit():
    # The entire survey is available. If it has 4 ppm error, the same
    # vector of threshold estimates fits two different banks.
    a,b = W[173]+DELTA, W[174]-DELTA
    ppm = R(1,10**6)
    distance = 0
    for i,g in enumerate(G):
        p,q,reported = (-5*ppm,3*ppm,-ppm) if i==173 else (0,0,0)
        require(max(abs(p-reported),abs(q-reported)) <= 4*ppm, 'common survey')
        x,y = read(a,g+p,12)[0],read(b,g+q,12)[0]
        distance = max(distance, x[1]-y[0], y[1]-x[0])
    require(distance < box(R(19374,100000))[0] < GAP, 'common noisy snapshot')
    print('T=12 with the same 4 ppm survey, distance %.9f' % (distance/D))


def history():
    # Matched normalized trajectories for different unknown banks. Scale
    # every speed v(g) by v(s)/v(g0), where g0 is the critical midpoint.
    # At g0 the common dimensionless trajectory uses the exact m=1 formula.
    # For all other stations this verifies the only numerical premise
    # needed about contact times. See the note for the all-time argument.
    g0 = G[173]
    require(g0-DELTA == W[173]+DELTA and g0+DELTA == W[174]-DELTA,'samples')
    require(all(read(g0,g,20)[1] for g in G if g!=g0), 'noncritical exits')
    # On [0.98,1.02] v lies in (0.8,0.84) and its derivative in (0.73,0.75).
    for x in (R(98,100),R(102,100)):
        sp = mul(SCALE_V,sine(x))
        require(sp[0]>box(R(80,100))[1] and sp[1]<box(R(84,100))[0], 'speed')
        derivsq = mul(mul(SCALE_V,SCALE_V),mul(scale(mul(PI,PI),1,36),
                                                 sub(ONE,mul(sine(x),sine(x)))))
        require(derivsq[0]>box(R(73,100)**2)[1] and
                derivsq[1]<box(R(75,100)**2)[0], 'derivative')
    eps = R(423,10**8)
    require(R(75,80)*DELTA < eps and R(84,73)*eps < RHO, 'scales')
    require(2*eps*(1+21*(1+eps)) < R(19,100000), 'early trace bound')
    require(2*eps*2 < R(19,100000), 'late trace bound')
    print('Time scaling witness, 351 noncritical base orbits exited by 20')
    print('With the analytic bounds, velocity traces differ by less than 0.00019')


if __name__ == '__main__':
    fixed_example()
    characterized_bank()
    unknown_bank()
    device_label()
    survey_limit()
    history()
    print('PASS. Supplementary alphabet sizes at T=10,12,14,20')
    print('Known fixed example              (1, 1, 3, 3)')
    print('Worst bank, decoder informed     (1, 1, 3, 3)')
    print('Uniform decoder, no device data  (2, 2, 3, 3)')

