# How often does the record change hands on a line?

[Experiment](README.md) · [Local rule](gate.md) · [Grid](passage.json) · [Prediction](geometry-plan.md) · [Exact continuous results](geometry.json) · [Returning paths](ring.md)

## Two different successes

Let $U$ denote the chronological product of contact gates. In path order A,B,C,D,E the target dependence after starting with a matched receiver pair is entirely in

$$U(XXXII)U^\dagger,\qquad U(XXXXX)U^\dagger.$$

Each becomes one signed Pauli word. Tracing out any nonidentity factor kills that word. A fresh particle D or E can therefore report $H$ along X exactly if a word becomes just X there, up to a known sign. With two completely mixed independent receivers only the first word occurs.

A **staged transfer** also requires a single X record on one source body at the last cut before any source meets either receiver. We score an additional test for removal of all dependence on H in the three original bodies together. Simply finding a correct fresh output can give a misleading impression of how the bit reached it. It may have been constructed for the first time on the new body.

The first sweep put D,E,A,B,C in that order. Give every integer gap from 1 through 7 equal weight, and use every permutation of the five speeds 0 through 4. Of 288,120 launches, 24,440 had a simultaneous triple. We report them as undefined for this pair rule. Of the 263,680 remaining, 27,700 had a source record at the cut, 3,181 gave a readable fresh spin, and **only one** did both. None gave two local X copies or a readable new body with completely independent receivers. This grid has many exact ties.

## Integrating the relative spacings

For a distinct check, keep the speed ranks and use four independent exponential gaps of equal rate. Dividing by their sum gives uniform volume in the positive simplex $\sum g_i=1$. Indeed the transformed density is proportional to $L^3 e^{-\lambda L}$ in the total length $L$, independently of the proportions. The result is also the spacing law between five independent uniform points conditional on the two extreme positions.

A pair in initial position order $i<j$ crosses only if $v_i>v_j$, at time proportional to

$$t_{ij}=\frac{g_i+\ldots+g_{j-1}}{v_i-v_j}.$$

[The enumerator](geometry.py) generates all possible adjacent exchanges of inverted speeds up to sorted order. For each sequence impose strict linear inequalities between consecutive times. The cone can be empty, including when a formally legal adjacent sequence cannot be realized by free motion.

Intersect triples of boundary planes with the normalization plane to get the vertices as primitive integer rays. Discard infeasible ones and lower-dimensional cones. Triangulate each distinct polygonal face and join each triangle to a strictly interior point. For rays $a,b,c,d$ the simplex fraction of that tetrahedron is

$$\frac{|\det[a,b,c,d]|}{(\sum a_i)(\sum b_i)(\sum c_i)(\sum d_i)}.$$

This follows by normalizing each column to unit sum and using barycentric coordinates. All operations determining the volumes use integers and fractions. For every one of the 120 velocity assignments the sum was exactly one. All 1,443 full-dimensional cells were checked by independently computing the crossings at an interior position. Zero-volume ties do not enter these averages.

## What survives this change?

| Event | Receivers at left, DEABC | Uniform choice of their two starting positions |
|---|---:|---:|
| A source X record before first mixing | 21733/207360 | 153989/5184000 |
| Either fresh output has the X record | 2429/207360 | 1661/172800 |
| Staged transfer | **1/3840** | **1/19200** |
| Staged with all original bodies jointly silent at the end | 1/3840 | 1/19200 |
| Fresh output when both receivers are independent and fully mixed | 0 | 5/20736 |

The last row comes from **18 distinct orders**, checked in the full five-spin matrix to norm error below $4.0\times10^{-15}$. None has a localized source record at the specified cut. In one such case the target term evolves through

$$XXXII\to XZZII\to XZYII\to XYYII\to XYZYI\to XYIYI\to ZYIXI\to IZIXI\to IIIXI$$

with signs suppressed until the final positive X. Neither the speed distribution nor the source and receiver roles are assumptions about a laboratory gas.

The two staged regions are reflections. In the first, the speeds in order DEABC are $(2,1,4,3,0)$. Write the gaps as $(i,h,g,f)$. AB must precede AC, equivalent to $f>3g$. BC then finishes before either receiver meets the source if $i>f+g+h$, which also places CE before CD before ED. The other pairs separate. At unit exponential rate the integral over the final inequality leaves

$$\int_{f>3g}e^{-2(f+g+h)}\,df\,dg\,dh=1/32.$$

The restriction on $f,g$ contributes a quarter of the unconstrained integral. Multiplying by the one allowed speed order in 120 gives $1/3840$. Including both reflections and ten choices of receiver positions gives $1/19200$. The full enumeration excludes other staged regions for this ensemble.

The four candidate unsigned Clifford rules from the [triangle test](gate.md) all gave this same staged fraction. On the broader fresh-output test two gave $1661/172800$ and two gave $97813/10368000$. These count a known read axis and allow calibration of sign. The full signed calculation for the chosen gate gives **347261/691200** correct decisions for a preassigned receiver without trajectory information, including every trial. This equals the result for always reading the initially leftmost of the two receiver paths under the uniform position assignments. A reading on a specified path assumes an instrument can access that path. Choosing a successful output with knowledge of the entire motion would require more information.

[The ring test](ring.md) removes the extra correlated pair and gives the detector a fixed place and clock. It changes both the allowed future interactions and the ensemble.
