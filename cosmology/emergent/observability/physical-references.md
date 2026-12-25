# Physical References, Observability and Predictive Information

**Relative Infinity™ · Manuscript for scientific review · 25 December 2026 UTC**

Martin Hajduch founded Relative Infinity™ and leads the scientific programme. His proposals for a physical reference, its degradation and recovery, the right-angle response and the finite-pulse benchmark motivate this study. OpenAI Codex contributed mathematical arguments, experiment design, implementations, analysis and writing. The separate derivations and code checks are internal. [Evidence register](validation.md) · [Protocols, revisions and jobs](runs.md)

## Abstract

A detector can reveal whether a source changed sign while giving no information about either sign individually. We quantify this distinction for a persistent apparatus with an unknown common orientation. For $N$ independent fair signs and exact reversal symmetry, every individual sign remains fair conditional on the entire record. The optimal probability of identifying the full string is exactly half that for identifying its $N-1$ adjacent products. For bounded errors we give the corresponding exact count of additional labels. In a classical wave model with a reciprocally coupled rotor, the registered reader recovered both adjacent products on 64 three-shot histories. One trusted sign then resolved the whole string. No rotor site passed the chosen continuous mechanical alignment test in these histories. Earlier data further suggest that the rotor can transmit relative information to a newly installed detector. We distinguish analytical consequences of symmetry, numerical evidence of attainment and laboratory questions.

## 1. What must be predicted?

[Hidden Phase](../../../foundations/hidden_phase/README.md) asks what information a brightness measurement omits. [Extended Clocks](../extended-clocks/README.md) asks when extended instruments give a common time reading despite different responses to an applied field. We ask what a measuring apparatus must retain or acquire to make a specified prediction.

Let $x$ contain the relevant material, apparatus and field variables, inputs, and any uncertain law. A policy $\pi$ gives the observer a record $d$ by time $T$. Include arrival flags and any visible calibration records. Let $K_\pi(d)$ contain every $x$ compatible with $d$ under the allowed errors. At horizon $H$ a decoder must approximate target coordinates $Y_j(x)$ to absolute errors $e_j$. For an intervention, specify whether the target is on the affected system or a separately prepared copy.

Give an informed encoder and the decoder the same record. Join two members of $K_\pi(d)$ if any target coordinate differs by more than $2e_j$. For a finite set and unrestricted coordinatewise predictions, the minimum number of additional fixed-length bits in the worst case is

$$
B_\pi=\left\lceil\log_2\sup_{d}\chi(G_{\pi,d})\right\rceil.
$$

Every message class is an independent set. Conversely, all targets of a given color have diameter at most $2e_j$ in each coordinate, so their coordinate midpoints work simultaneously. This proves the formula including equality at the boundary. It also gives an operational prediction horizon as the first sampled horizon where $B_\pi$ exceeds the available budget for nested target histories. Restricted physical outputs or an encoder lacking the record require a separate argument. See the [earlier formulation and intervention budgets](receiver-paper.md).

An earlier [fixed-law test](README.md) used the same nine preparations and the same 65 times for two tasks. The largest sampled rate difference was $7.51105\times10^{-5}$ at allowed error $10^{-4}$. The smallest pairwise maximum position difference was $6.49416\times10^{-6}$ at error $10^{-6}$. One rate prediction and nine position labels thus suffice on those numerical histories, requiring zero and four additional fixed-length bits respectively. The earlier comparison between two different interaction laws also missed both short-window rate forecasts. Uncertainty in the law, initial material and surrounding field must be specified separately.

## 2. A persistent orientation

Let $S=(S_1,\ldots,S_N)$ consist of independent fair signs. Let $D$ be the complete permitted observation, including any late or missing flags. Assume

$$
\mathcal L(D\mid S=s)=\mathcal L(D\mid S=-s).
$$

A common hidden half-turn with equal weights, independent of the source and carried through an equivariant apparatus, gives this equality when the noise respects it. A known absolute orientation can break it. A fair marginal orientation alone is insufficient if correlated with the signs.

### Exact information and guessing

Set $R_i=S_i S_{i+1}$ for $1\le i<N$. A plus denotes agreement and a minus a change. The map $S\leftrightarrow(S_1,R)$ is bijective. Each product vector labels the pair $\{s,-s\}$. Under the symmetry these two words have equal posterior weight for almost every record. Hence, in bits,

$$
H(S\mid D)=1+H(R\mid D),\qquad
I(S;D)=N-1-H(R\mid D).
$$

Also $P^\star(S\mid D)=P^\star(R\mid D)/2$, where $P^\star$ averages the largest posterior mass over records. Each individual sign is conditionally fair. Every reversal-invariant function factors through $R$. For instance, $++-$ and $--+$ have the same two products $(+,-)$. Supplying either first sign resolves that example.

The bound $N-1$ is sharp exactly when $D$ determines $R$ almost surely. A detector that never responds also respects the symmetry, yet reveals nothing. The physical calculation must establish attainment. A blind derivation used products with the first sign. Taking successive products, or accumulating them, converts between the two descriptions. [Question](sequence-review-question.md) · [Analysis and counterexamples](sequence-review.md)

### Bounded errors and prediction

For worst-case guarantees take the **sets** of permitted records to be identical under reversal, including all nuisance choices. For each attainable record let $m(d)$ be the number of compatible product vectors. There are exactly $2m(d)$ compatible sign strings. If $m_*=\max_d m(d)$, the additional fixed-length costs of exact identification are

$$
B_R=\lceil\log_2 m_*\rceil,\qquad
B_S=1+B_R .
$$

Indeed every distinct requested answer needs a different label at that record, and both parties can enumerate compatible answers. If the records already determine the products, any one genuine sign is necessary in information content and sufficient as a label. If the products remain ambiguous, that label alone need not suffice. Any future target constant on each reversal pair is predictable once all the products are known and other nuisance variables cease to affect it within tolerance. A reversal-odd target with difference greater than twice tolerance needs additional information. The statement concerns the specified target. Inferring past signs alone does not forecast a new independent sign.

For a fixed partition into $K$ nonempty segments with **independent reversal symmetries of the complete experiment**, each orbit contains $2^K$ words. Within-segment products give $N-K$ bits at most and the full-word worst-case cost exceeds their cost by exactly $K$. An ideal apparent sign channel $Y_i=F_i S_i$ with independent fair $F_i$ carries no information about any sign pattern. Physically rotating an apparatus on each use need not realize that channel if it retains additional memory.

If a noisy trusted label is supplied independently with error probability $p\le1/2$ after perfect product recovery, the whole-string guessing probability becomes $1-p$ and the information becomes $N-h_2(p)$ with $h_2$ binary entropy. One label error reverses the entire string. This is a stochastic statement. A radius alone specifies no error probability.

## 3. A material realization in a model

Use the [local Hamiltonian](local-forecast.md) on a periodic line. Two two-component waves $u,v$ interact through densities and $-\lambda J_2^2/2$, where $J_2=|u_2|^2-|v_2|^2$ and $\lambda=1/3$. A propagating field $f$ links identical oscillators $q$. An initially displaced patch near $x=-1.5$ launches the signal. The detector at $x=1$ participates in the evolution. Add the [rotor](rotor-forecast.md) interaction

$$
\mathcal H_{\rm ref}=\tfrac12 b\ell^2+g f^2 R_\phi,\qquad
R_\phi=-2\operatorname{Im}(u^\dagger B(\phi)v),\qquad
B(\phi)=\begin{pmatrix}0&-i e^{-i\phi}\\i e^{i\phi}&0\end{pmatrix}.
$$

Here $\dot\phi=b\ell$ and $\dot\ell=-g f^2\partial_\phi R_\phi$. The field receives acceleration $-2gfR_\phi$. At equal occupation the sign chooses $c_S=(1-iS,1+iS)/2$ in $(u,v)=c_S(W,\bar W)$ with the same resting profile $W$. Write $Z=\mathrm{diag}(1,-1)$. Then $c_{-S}=iS Z c_S$ and $ZB(\phi+\pi)Z=B(\phi)$. The currents and common densities are unchanged. A half-turn of the reference and simultaneous sign inversion preserve the reciprocal force and torque, the oscillator, and the transformed evolution by uniqueness. A pilot interaction depending on $\phi-\psi$ retains the symmetry if the pilot rotates too. This proves the required record symmetry on the paired histories even with backreaction.

The original phase-insensitive receiver had a larger symmetry under independent constant component phases. [Swapping copies](closed-record.md) left 45 conjugate ambiguities among 96 inputs. A coherent intervention or a change to the interaction inside the apparatus changes what can be detected. Instrument design is part of the hypothesis.

### Right-angle control

At a known initial angle $\pi/2$ the resting projection vanishes for the whole undriven trajectory. Under smooth dependence write the material and rotor response to prescribed $j=gf^2$ as $L[j]+Q[j,j]+O(\|j\|^3)$. Sign exchange at fixed angle is equivalent to reversing $g$. Substitution in the field force gives a cubic contribution even in $g$. Its first feedback is also even. The first permitted signed oscillator difference is $g^3 A^5 C_b+O(A^7)$ for actuator peak $A$. With equal projected currents in the two components, component exchange and angle reflection force exact cancellation. This reasoning allows a nonzero coefficient only when the exchange symmetry is broken.

For $b=1$ the [variation and direct wave comparison](weak-record.md) found a peak signed coefficient near $-9.17\times10^{-7}$. In the weak regime, halving amplitude or coupling gave contrast ratios near 32 or 8. Four of the five amplitudes remained below the chosen discrimination threshold. The seven $b=256$ histories retain their signed momentum failures. Resolving a leading term numerically does not establish an operational reading.

## 4. Restoration has more than one objective

A second rotor with angle $\psi$ serves as the pilot. At fixed total angular momentum and reduced inertia $\mu$, the relative angle $\theta$ and velocity $\nu$ evolve under a prescribed $\kappa(t)(1-\cos\theta)$. For uniform independent initial half-widths $D,V$, continuous free retention in $\pm w$ for $T$ requires that the release angle and its **unwrapped** free endpoint both lie in $[-w,w]$. The Jacobian to those endpoints is $T$. Hamiltonian area preservation bounds the fraction by $\min(1,w^2/(DVT))$.

The specified $D=\pi/4,V=\pi/256,w=\pi/8,T=24$ give $2/3$. Two finite rectangular pulses of width $1/8$ and normalized heights $4/21,11/21$ separated by 42 units attain the bound by inverse containment for the full sine torque. At saturation the successful endpoints are independent uniform on the square. Their kinetic energy and the nonnegative energy of failures require mean signed work at least $(37/288)\mu(w/T)^2$. The [mechanical analysis](hold-record.md) strengthens this by accounting for the area occupied by failures. Neither bound prices acquiring a bit.

A moving controller with two spatial interaction regions supplies energy and takes recoil. The projected rotor area can now change. Two calculations estimate a success fraction of 0.66668250 at one controller setting. The boundary calculation assumes coverage of a regular inverse branch. The small excess remains conditional. The separate wave study uses a **different** initial ensemble with actual angular momentum from an earlier shot. Applying the uniform ceiling to that experiment would be unjustified.

## 5. Did the physical apparatus reach the information bound?

We fixed a decision using only earlier timed interventions, then applied it to an apparatus with a moving controller. The first test with a supplied angular relation recovered individual signs through three uses on 32 held-out histories. Its third use was exploratory. The original controller with smaller incident energy missed four third-use appointments. [Recovery and failures](restore-record.md)

In a new [publicly registered test](sequence-forecast.md) the orientation was hidden once for all three shots. Both signs, both old offsets, both installation errors and both hidden orientations were enumerated. The permitted record consisted of the late displacement and velocity readings on each shot. The classifier used neither angle nor elapsed gate time.

| Answer requested on 64 full histories | Correct with fixed rule | Theoretical limit under exact symmetry |
|---|---:|---:|
| Each absolute sign | 32/64 at every use | 1/2 |
| Both adjacent products | 64/64 | 1 |
| Whole string without a trusted label | 32/64 | 1/2 |
| Whole string given the first sign | 64/64 | 1 |

Every cross-class pair of histories separated under the registered coordinate errors. The smallest remaining gap was 0.01666586. The 1,536 comparisons share the same 64 histories. The fractions are exhaustive counts on this grid. They are neither independent experimental repetitions nor continuum error bounds. Under the assumed error sets the two sign relations exhaust the accessible information about these three fair signs. No rotor site passed the continuous relative alignment test. A mechanically successful hold and a successful decision must be scored separately.

The [detailed account](sequence-record.md) gives the energy, timing, angular, translation and replacement ledgers. Three uses consume fresh matter, field and oscillator preparations, positioning and timing. A prepared pilot still requires a relationship to the source if absolute signs are wanted. [Numerical controls and separate implementation](numerical-review.md) distinguish numerical agreement from specialist review.

### What changes when the receiver forgets earlier readings?

On 16 older untreated histories the timed decision recovered the two products only eight times. A retrospective search found that the final velocity of the third fresh detector alone separated all four classes with a minimum remaining gap of 0.00126896. Only the local rotor fields were carried through the interacting dynamics. We froze the tap and nominal table and gave each inter-shot wait an unknown change of plus or minus 0.125 model units. The [terminal velocity test](memory-record.md) recovered both relations on all 64 new histories with a minimum remaining gap of 0.00093312. Replacing the carried rotor by its first-shot state makes all four product classes equally likely at every terminal output. Thus the transferable evidence of earlier signs resides in the retained apparatus. This control assumes exact installation of the fresh waves. It establishes no storage guarantee for longer strings.

### Why a broader input set can need two measurements

For a fixed grid of possible readings, let $A_{xy}$ contain every coordinate where the two error intervals for histories $x,y$ are disjoint. Only pairs with different target answers matter. A fixed subset $J$ of raw coordinates permits exact identification under independent closed coordinate errors if and only if $J$ intersects every $A_{xy}$. Necessity follows by choosing a shared value in each retained interval intersection when a pair is missed. Sufficiency follows because no allowed reading is then compatible with two answers. This is a finite hitting-set problem. With correlated errors the disjoint-interval test remains sufficient.

A [retrospective calculation](numerical-review.md#how-many-coordinates-are-needed) on 144 histories with a broader set of possible pilot angles required exactly two among the 66 sampled coordinates of the last shot. Every single coordinate missed at least one pair, while displacement and velocity together at time 5.75 intersected every required set. This statement concerns the supplied finite grid, mixed numerical resolutions and declared error boxes. It does not bound continuous choices of sample time, other sensors or arbitrary scalar functions of already collected data.

## 6. Relation to established results

* [Witsenhausen on zero-error coding with side information](https://ieeexplore.ieee.org/document/1055607/) relates characteristic graphs and chromatic numbers when the transmitter lacks the side information. Our common-record encoder colors each conditional set separately. The distinction matters for the cost.
* [Bartlett, Rudolph and Spekkens](https://arxiv.org/abs/quant-ph/0610030) review relational encodings without a shared frame. [Optical differential phase modulation](https://pages.jh.edu/bcooper8/sigma_files/SPOT/Reference/PPD/Phase%20Diversity%20Techniques%20for%20Coherent%20Optical.pdf#page=2) already uses changes between successive phases. We claim no priority for taking adjacent products or for eliminating a common orientation.
* [Bartlett and colleagues](https://arxiv.org/abs/quant-ph/0602069) define an operational lifetime for a quantum reference at given accuracy. [Ahmadi, Jennings and Rudolph](https://arxiv.org/abs/1005.0798) study repeated measurements, retained records and correction of drift. Here the reference is classical, spatially extended and subject to a specified torque. Three uses cannot determine a lifetime law.
* [Dupays and colleagues](https://arxiv.org/abs/2104.00999) use kicks to manipulate momentum distributions of quantum gases. Our mechanical objective is continuous retention after finite sine pulses. The use of phase-space area and kicks is established.
* [Villaverde, Barreiro and Papachristodoulou](https://journals.plos.org/ploscompbiol/article?id=10.1371%2Fjournal.pcbi.1005153) study structural parameter identifiability. Our [earlier blinded transfer](active-findings.md) estimates a coupling within an assumed model and tests different inputs. It cannot identify an unrestricted physical law.

The candidate contribution for review is the combination of explicit reciprocal dynamics, a symmetry limit, a measured numerical margin for attaining that limit and controls which distinguish physical memory, mechanical alignment and a decision rule. The comparison above is targeted. Mathematical priority and experimental relevance remain open.

## 7. Scope and reproducibility

Each forecast and its public timestamp, internal pinned revision, job assignments and comparison appear in the [run ledger](runs.md). The working assumption of unique smooth finite-time evolution and the empirical grid allowances require specialist review. Earlier field histories retain [unresolved energy residuals](energy-findings.md). The [fibre proposal](fibre-pilot.md) concerns conventional nonlinear optics and has separate calibration limits. No apparatus here distinguishes a new gravitational law, establishes a universal energy cost or demonstrates a new physical dimension. The scientific decision is whether these specific, reproducible model results merit external scrutiny.
