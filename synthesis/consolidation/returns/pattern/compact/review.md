# A local route to the compact-packet theorem

Research note for Astra and Martin Hajduch • 22 December 2026

## Review of the exact example

The profile, normalization and three label-count orders in Section 3 check out. For receiver B, the map from positive relative velocity to output history is uniformly Lipschitz in log relative velocity. In the first bin use the ordinary derivative bound 1+T. For the lower bound use observation time 6/r at the smaller of two relative velocities separated by a factor of four. The reporting constraint holds. One can strengthen the result by allowing only dyadic measurement times. Choose relative speeds 6/4^j with j ≥ 3 and 4^j ≤ (T−12)/(1+b₀). Their distinguishing observations occur at 4^j. The original upper bound applies to the restricted observations. Thus logarithmically many time samples suffice to preserve the double-logarithmic bit law.

The observed growth follows from persistent translation and accessible records. A classical rigid translating pulse with the same estimates would do. The role of the nonlinear equation is to realize these conditions and enable a same-input comparison with a unitary evolution.

## A local uniformity lemma

Use the original nonadaptive array and reporting rule. First restrict to array centres satisfying αt ≤ x ≤ βt inside a fixed positive interior cone. Early observations may be included. Let I be a nondegenerate closed phase interval. Assume:

1. Finite-time window readings depend continuously on phase. On I a continuous speed b lies strictly inside (α,β), and has no constant subinterval.
2. Each phase has a late-time isolated profile in this cone. Write H(θ,q) = Wθ(x−b(θ)t−s(θ)) for its predicted fraction of the full conserved total. Directions, offsets and shapes are fixed by the phase. Assume s continuous and Wθ uniformly Lipschitz in displacement and continuous in θ in the supremum norm. The offsets need not be known by the detector.
3. For each phase separately, the sup over cone windows of |y−H| tends to zero as time tends to infinity. A uniform rate in phase is unnecessary. Require a uniform near/far contrast for H between distances ≤6 and ≥D, exceeding 2ε+2η for some fixed 0<η<ε. Here D>6 is finite.

**Claim.** On some nondegenerate closed subinterval J of I, the cone array needs Θ(T) labels. Consequently the full family and unrestricted array need at least Ω(T) labels.

For integer n let F_n contain phases whose error is ≤η on every permitted cone query at time ≥n, allowing unbounded deadlines. Each is closed by continuity at each fixed query, including for an uncountable query set. By hypothesis their union covers I. Baire's theorem gives an F_n containing a relative open interval. Take a nondegenerate compact subinterval J there. The speed image has positive length.

For the upper bound cover the early histories on J by finitely many sets of diameter ≤ε, using joint continuity on the compact finite-time domain. Also partition J finitely so the profiles with offsets incorporated have sup diameter ≤ε−η. Intersect with speed bins of width (ε−η)/(LT), L a positive uniform displacement Lipschitz bound. Late differences are at most 2(ε−η)+2η. The total number of labels is O(T).

For the lower bound take t=(T−12)/(1+β). Pack the speed image with spacing (D+7+2 max|s|)/t. At the nearest array centre to one actual pulse, its distance is ≤6 and the other is ≥D. The centre lies inside the cone at sufficiently large t by the strict uniform speed margin on J. This proves pairwise incompatibility and Ω(T) labels. The lower bound also survives restriction to that single array snapshot.

This is an existence argument. It does not name J, give a finite onset time, establish the conditions for the actual data, or supply an upper bound on the full phase family or unrestricted array. For the latter, all other observable branches and outer regions need control. If offsets or profiles lack continuity, address this before using closedness.

## Initial-field calculation for separation 12

Use Saalmann, https://arxiv.org/abs/1807.00623, equations (1.1), (2.2), Definition 2.1 and Theorem 1.2. Change the sign of the second field to map the conventions. Put λ = −exp[(-h−ia)/2]. For the common real bump, the spatial system has diagonal d,−d with d=i sinh(−h−ia)/2 and equal off-diagonals −i cosh[(-h−ia)/2] times the amplitude. At the two vacuum gaps of length four use G=diag(exp(4d),exp(−4d)). For zero-phase middle and outer transfers C,O let U=GCG. Outer phase rotation conjugates O by diag(1,exp(iθ)) or its inverse. Each real centred bump gives a symmetric transfer by reversal of the ordered product and transpose. Thus U is symmetric too.

Up to nonvanishing free factors the decay test is

    F = A + B cos θ
    A = O11² U11 + O12 O21 U22
    B = O11 (O12 U21 + O21 U12).

Indices here start at 1. When B is nonzero, continue the real contour −A/B = cos θ. Near a simple root the phase derivative follows by implicit differentiation. This separates initial packet dynamics from the phase parameter and makes interval verification more tractable.

Run python branch_probe.py with NumPy and SciPy. It follows one seeded root only. No time evolution or outcome data are used. The residual checks compare the direct product and the cos θ form using different solver tolerances. They are numerical diagnostics, not rigorous enclosures.

Suggested first cone 0.04 ≤ x/t ≤ 0.11, phase index j in [13,15] with θ=jπ/16. Verify a simple root with nonzero speed derivative, isolate it from all other velocities entering the cone and rule out spectral singularities. The sampled inner fractions exceed 0.35, providing ample potential contrast. The local extremum near j=11.33358 is a candidate merger and should be handled separately. A cone theorem for each datum does not automatically control every phase. Check genericity of the specific family and separation of the reflectionless asymptotic profiles before applying the lemma.

## Nine-packet data audit

If the earlier 8×8 phase control used equal mirrored packets, identical phase alphabets and symmetric central intensity only, the 64 preparations have 36 reflection orbits. A result of 33 labels is compatible with that ceiling. Check the equivalence classes as a code audit. The corresponding nine-packet binary family has at most 136 reflection orbits under the analogous assumptions.
