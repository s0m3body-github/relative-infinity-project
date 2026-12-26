# What would close the full-interval bound?

[Review index](README.md) · [Current proof](../hidden-phase/paper.md) · [Propose a proof or counterexample](https://github.com/s0m3body-github/relative-infinity-project/issues/new?template=hidden-phase.md)

The [main paper](../hidden-phase/paper.md) uses an asymptotic estimate for one preparation at a time. This suffices for the full-interval lower bound and matching order on suitable subintervals. There are two ways to strengthen the result. A uniform **fixed error** would settle the order on the whole interval. A uniform **vanishing error** with a continuous shift would give the [coefficient](coefficient.md) as well. The [proposed aperture proof](uniform.md) pursues the second route directly from finite-time scattering. Its hypotheses, scaled residue argument and boundary limit remain open to scrutiny.

## Which asymptotic result is used?

Use $(u,-v)$ in both sources to match the signs in Section 2. At preparation each component is smooth with compact support. The map from the closed phase interval into either weighted data space below is continuous, hence its image is compact. This checks regularity without assuming uniform asymptotics.

* **Aaron Saalmann.** [Theorem 1.2](https://arxiv.org/pdf/1807.00623#page=3) and [Definition 2.1](https://arxiv.org/pdf/1807.00623#page=4) require $G_N\cap(H^2\cap H^{1,1})^2$. Both components have two square-integrable derivatives, with a first spatial weight on the function and first derivative. The transmission coefficient has no real or imaginary axis zeros and precisely $N$ simple second-quadrant zeros. Here $N=2$. For each preparation the theorem gives a reflectionless comparison with nonzero adjusted constants and component errors at most $Ct^{-1/2}$ after $t_0$ throughout a fixed closed interior cone. The constants can depend on the preparation and cone. See also the [2019 dissertation](https://kups.ub.uni-koeln.de/9656/). We use the theorem numbering and quantifiers of the 2018 preprint.
* **Cheng He, Jiaqi Liu and Changzheng Qu.** [Equations (1.3)–(1.4)](https://arxiv.org/pdf/2307.15323#page=2) require $(1+|x|)f^{(j)}\in L^2$ for each component and $j=0,1,2$. [Definition 2.15](https://arxiv.org/pdf/2307.15323#page=20) asks for finitely many simple upper-plane zeros, a positive real-axis lower bound for the transmission modulus and distinct pole moduli to separate velocities. [Theorem 1.1 and Remark 1.2](https://arxiv.org/pdf/2307.15323#page=3) concern the solution of their inverse problem. [Theorem 9.1](https://arxiv.org/pdf/2307.15323#page=62) distinguishes rays at and away from soliton velocities. Inside the cone the stated $O(\tau^{-3/4})$ is the error **after** including the radiation terms. One cannot quote that power as the error of the soliton alone.

**How the spectral hypotheses match.** Compare determinants before comparing symbols. With the original parameter $\zeta$, Saalmann (2.6) uses columns $(-,+)$. He, Liu and Qu use $(+,-)$ in [equations (2.9)–(2.14)](https://arxiv.org/pdf/2307.15323#page=7). Their scattering matrix is the inverse and the diagonal coefficients are related by conjugate reflection. Under their squared variable $\lambda=\zeta^2$ a quadrant-II zero $\zeta_j$ gives an upper-plane location $\overline{\zeta_j}^{\,2}$, using also the sign symmetry. The two moduli are $e^h,e^{-h}$ with $h>0$. These locations differ in convention from $w_j=\zeta_j^{-2}$ in our residue equations. Do not copy norming constants between the variables. See [Definition 2.4 and (2.53)](https://arxiv.org/pdf/2307.15323#page=11) and our [conversion check](norming.md).

The [count](../../../../synthesis/consolidation/returns/pattern/compact/balls/proof.md) gives simplicity and excludes resonances. On the finite parts of the axes continuity and compactness give a common positive lower bound. On the tails the [analytic estimate](../hidden-phase/certificate.md#2-closing-the-contour-and-excluding-the-tails) bounds the real part away from zero. This also handles the limiting ends of the transformed real line. These checks cover the spectral assumptions. They do not prove a uniform inverse estimate.

## Question for a scattering specialist

For the three packets in [Section 4](../hidden-phase/paper.md#4-a-phase-invisible-to-every-initial-aperture), does each phase $\theta_0$ have a relative open neighbourhood on which the error in Saalmann (1.4) tends uniformly to zero for $|x/t|\le0.2$, with adjusted pole strengths bounded above and away from zero? Estimates must include rays with $x/t-b(\theta)=O(1/t)$ and varying phase. Which step controls the constants when approaching a soliton ray? An alternative would be to verify this directly for the finite aperture charge, or exhibit a failing sequence of phases, rays and times. The request concerns a moving family of data and rays together. The cited fixed-data conclusions alone do not supply this quantifier.

## One sufficient target for a specialist

A weaker result would settle the growth order. In a relative open neighbourhood of each phase, suppose there is a common onset after which all allowed array readings are within 0.005 of $W_\theta(X-b_\theta t-s_\theta)$, with one finite real shift per phase. A finite subcover gives a common onset. If shifts differ among neighbourhoods, select one for each phase. We do not require a continuous selection.

**The shifts are then bounded automatically.** Otherwise take phases tending to a limit $\theta_*$ along which $|s_\theta|\to\infty$. Fix one time after the common onset so late that a site $12k$ within six of $b_*t+s_*$ is inside the cone. This is possible because $b_*$ is strictly interior. Fix that site and time for the rest of the argument. By [Section 7](../hidden-phase/paper.md#7-from-the-tail-integral-to-a-common-start), the limiting preparation reads more than $0.2574-0.005$. Along the sequence the distance to the shifted centre eventually exceeds 42, so the same reading is below $0.000013+0.005$. Finite-time continuity contradicts these disjoint bounds. The reporting deadline for this witness is finite.

**Covering the histories.** On the compact profile parameter range take a common spatial Lipschitz bound L. Cover the profiles in the supremum norm by finitely many sets of diameter 0.002. Divide the bounded displacement range into bins of width 0.002/L. Divide the velocity interval into bins of width 0.002/(LT). Inside one combined bin the late readings differ by at most

$$
2(0.005)+0.002+0.002+0.002=0.016<0.02.
$$

The three smaller terms pay separately for shape, shift and velocity. Continuity on the fixed earlier time interval permits a finite further subdivision independent of T. Only the velocity partition grows with T. This would give at most a constant times T labels and match the [lower order](history.md) throughout the full phase interval.

The individual estimate allows an unbounded onset across phases. A countable cover by closed sets with different onsets need not admit a finite subcover. This is where the main proof still uses Baire category and density. A counterexample to uniform onset would leave other routes to the upper bound open.

## The receiver at phase index 14

At index 14 the speed is about 0.07651116537. The [zero-offset argument](matched.md) bounds the limiting reading below by 36.9898% **conditional on the stronger scattering hypotheses**. It requires the exact speed. An arbitrarily small fixed speed error eventually changes the observed displacement without bound. The main paper's almost-everywhere result alone cannot decide a designated speed.

## What the spectral samples can test

The [sampled branch](data/branch.json) uses separation 12 and phase index j in units of π/16. It contains 257 evenly spaced indices from 13 to 15 plus distinct points from the two sequences 14 ± 4⁻ᵏ, k = 0 through 8. The total is 267. The columns a and h describe the zero with positive h. Reflection gives the right-moving partner at negative h. The speed column records the positive magnitude. The inner fraction is the prediction within six rest-coordinate units on either side, divided by 2.4.

The [numerical replay](replay.py) solves the two packet transfer equations together and continues their affine combination in the cosine of phase. It compares angles, rapidities, charges, speeds, local derivatives and inner fractions to the table. The sparse direct residuals in the archive came from a separate propagation of the whole initial profile. They are retained for comparison. Sampled positive slopes do not establish strict monotonicity on the continuum.

The [earlier bounded search](data/survey.json) used a different phase convention, mπ/128. It flagged m = 99, 107, 36, 76, 92 and 157. Its zero-offset profile estimates omit formation shifts, interference and radiation. The later contour proof concerns only the stated interval, and does not certify the proposed stationary merger near j = 11.333584.

## A prospective detector comparison

Use the same compact packets for linear Dirac and massive Thirring evolution. Nest 33, 65, 129 and 257 phases. At laboratory times 400, 800, 1600, 3200 and 6400 retain the fixed central window, the moving reference window and every site 12k in the right cone from 0.04t to 0.11t. Use radius 12 and reporting deadlines 1.11t + 12. Keep simultaneous snapshots separate from cumulative records. Retain the primary one-percentage-point tolerance and the 0.5 and 2 pp alternatives. Approach the moving reference speed geometrically as well.

See the [subsequent protocol](prospective.md) and [results](returns.md) for what was actually tested. A finite set of preparations eventually has a finite label ceiling. Even perfect agreement on those grids cannot establish the continuum upper bound.
