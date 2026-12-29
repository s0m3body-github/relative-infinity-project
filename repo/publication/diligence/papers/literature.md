# What must be credited before claiming originality?

**Search record, 29 December 2026.** This is a targeted comparison of primary papers, abstracts and cited predecessors. No candidate has a completed novelty review. The references below name the overlap that a skeptical reader should try to enlarge. Searches used arXiv full text and public scholarly indexing. Unavailable full texts remain open.

## Extended Clocks

Search terms included *massive Thirring*, *solitary wave*, *linearized*, *squared eigenfunctions*, *inhomogeneous mass*, *modulation*, *response*, *gap solitons*, *local defect* and *apodized Bragg gratings*. The optics terminology matters because a spatially varying cross-coupling can play the role of a prescribed mass.

| Record checked | Existing ingredient | Comparison still needed |
|---|---|---|
| [Kaup and Lakoba, 1996](https://doi.org/10.1063/1.531392), [indexed abstract](https://inspirehep.net/literature/397683) | Squared eigenfunctions of the massive Thirring system and direct–adjoint pairings. Abstract only. | Read the full kernel and citing perturbation work. Project the same prescribed cosine mass onto the same centre phase. Is the fourth coefficient already tabulated in different variables? |
| [Pelinovsky and Shimabukuro, Proposition 3.2 and §3](https://arxiv.org/pdf/1411.2130#page=8) | The translation and gauge modes, generalized eigenvectors and the isolated zero eigenvalue are familiar in the linearization. | Their transverse spectral perturbation has a different input and output. Check whether an equivalent reduced resolvent identity for fixed charge is implicit in this literature. |
| [Mak, Chu and Malomed, equations of the localized defect](https://arxiv.org/pdf/nlin/0212031#page=4) and [Mak, Malomed and Chu on apodization](https://arxiv.org/abs/nlin/0405036) | Local changes to Bragg coupling, pinning and motion under varying reflectivity precede this project. The latter was screened by abstract. | Match nonlinear coefficients, drive, gauge, observable and order before equating a motion law with a centre frequency susceptibility. |

**Claim to put before a specialist.** For the specified bare family and prescribed mass, do earlier formulas or inequalities imply $0<\Delta J<\Delta T$ for every distinct ordered pair at equal $K$? Search separately for the [temporal coefficient](../../../../cosmology/emergent/clock_fourth.md) and [two monotonic ratios](../../../../cosmology/emergent/clock_signs.md). Prior art for the coefficient could leave the sign comparison as the contribution. The [local analytic implication](../../../../cosmology/emergent/clock_bridge.md) uses standard inverse and implicit function arguments. A physical theory of time does not follow.

## Calibration

Search terms included *arithmetical complexity of Sturmian words*, *binary rotation words fixed interval*, *finite cover automata*, *zero-error side information*, *physical measurement oracle* and *time cost of measurement*.

* [Frid and Jamet, p. 2 and references 6–7](https://arxiv.org/pdf/1302.3722#page=2) trace cubic growth for fixed interval length to [Cassaigne and Frid](https://www.sciencedirect.com/science/article/pii/S0304397507002034) and Frid's lower bound. The former abstract gives a cubic upper bound and exact expressions in special regimes. The latter full text still needs review. Drop any suggestion that cubic growth itself is new. Compare the **fixed initial phase**, restricted slopes, common remaining horizon and exact count of states across calibrated starts. Distinct factors and necessary states answer different questions.
* The [original review](../../../../synthesis/consolidation/world/relational/observer/calibration/review.md) already credits [Witsenhausen](https://doi.org/10.1109/TIT.1976.1055607) for confusability colouring. [Beggs, Costa and Tucker](https://arxiv.org/pdf/0911.3836) explicitly connect algorithmically controlled measurements to time costs. Search descendants for a one-use gain message with bounded noise, prepared scattering delays and a bank that stays fixed across the recording. Charge the clock and distributed access explicitly.
* The most distinctive comparison to defend is [the same hardware at two deadlines](calibration.md), with a disclosed versus undisclosed bank and a permanent label supplied before the trial. A counting exponent alone is weak grounds for submitting.

## One-bit memory and photon thresholds

The [proof review](agency-proofs.md#prior-work-and-proof-checks-after-the-first-pass) maps the binary filtering threshold and the likelihood-ratio quantizer theorem onto the two studies. It separates the first-deadline comparison and the fixed-detector redraw costs from the established results.

## Device-specific reversal

Search terms included *Stinespring unitary extensions*, *same channel implementation*, *reversing physical processes*, *tabletop reversibility*, *coherent control* and *isometry adjointation*.

[Aw et al., §III](https://arxiv.org/pdf/2308.13909#page=5) explicitly warn that reversing a dilation can depend on its implementation. [Abbott et al.](https://arxiv.org/pdf/1810.09826#page=5) distinguish implementations under coherent control. [Universal adjointation](https://arxiv.org/pdf/2401.10137#page=2) studies a black-box task with an unknown isometry. Here every column on the blank input subspace is fixed and one uses the actual inverse of each device after an intervening copy.

A short way to assess how much mathematics remains is to set $V=UJ$ in [the circuit](../../../../foundations/agency/echo.md). Replacement gives $V^\dagger Z_M V=0$. Thus $V$ and $Z_M V$ have orthogonal images. For any orthonormal pair $w_0,w_1$ perpendicular to the range of $J$, impose $U w_i=Z_M V|i\rangle$ along with $UJ=V$. These prescriptions are isometric on orthogonal subspaces and extend by completing bases. With distinct nonblank environment states $e_1,e_2$, take

$$
w_0=|0,e_1\rangle,\qquad
w_1=\bar h |1,e_1\rangle+\sqrt{1-|h|^2}|0,e_2\rangle .
$$

Then $\langle w_1|X_M|w_0\rangle=h$ fills the disk. In the retained early circuit the probe fidelity is $(3-\operatorname{Re}h)/4$ and the joint return stays at $1/2$. This identifies the circuit-level tradeoff as the narrow claim to compare. Treat it as a worked example or short note until the same accessible ports and intervening operation have been checked in prior work.

## Measurement dependence

Search terms included *CHSH mutual information*, *multiple runs*, *measurement dependence*, *binomial tail*, *threshold event* and *relative entropy*. There is an **exact overlap**.

For one trial and uniform settings put $q=(4+S)/8$, $q\ge3/4$. The unrestricted minimum in [Hall and Branciard, Eq. 29](https://arxiv.org/pdf/2007.11903#page=5) is

$$
2-h_2(1-q)-q\log_2 3=d_2(q\Vert3/4).
$$

This is exactly the one-trial specialization of the [Delft calculation](../../../../foundations/agency/uncertainty/delft.md). It carries no general causal implementation guarantee. [Pope and Kay](https://arxiv.org/pdf/1304.4904#page=2) already treat dependent runs with a largest conditional string probability constraint. Distinguish their cost from mutual information about the entire string.

The remaining observation is that the threshold event has the same frequency in every row and column of the losing-string construction. Reweighting the event and its complement attains the binary divergence while keeping both marginals. The grouping inequality is standard. Check prior work on symmetric event bounds and excess-distortion coding before claiming originality even for this finite-run formulation. The 4.67751 bits for certainty in the first campaign price a hypothetical model. They do not measure actual dependence in Delft. Keep this as a remark.

## Four stations

[Bancal et al., supplementary equations 4 and 5](https://arxiv.org/pdf/1110.3795#page=7) give the obstruction, the explicit state at 7.2014 and the reported quantum value 7.3481. [Li, Hu, Deng and Scarani, Eq. 5](https://arxiv.org/pdf/2608.05271#page=3) give a different inequality for the same retained marginals, the linear cluster input and the critical white-noise visibility. A stronger violation of one expression alone cannot rank the required receiver signals.

**Closest quantitative precedent.** [Steven W. Jones’s forced-signaling project](https://github.com/stevenwarejones/forced-signaling) defines the same minimum total variation per setting change under conditional locality. Its [manuscript](https://github.com/stevenwarejones/forced-signaling/blob/main/paper/main.tex) and [verification inventory](https://github.com/stevenwarejones/forced-signaling/blob/main/paper/MANIFEST.md) give the coefficient 8 for a specified cluster score, the exact cluster optimum, completions that hide all pair signals and the white-noise curve. Jones also considers how the settings omitted from a correlator are chosen on signalling data. Here the two full retained tables already obey no-signalling, so those choices agree. The repository describes its human-review limitations. Its [archived release](https://doi.org/10.5281/zenodo.21962607) and current working manuscript may differ.

The broader method has substantial precedents. [Chaves et al., Eq. 7](https://arxiv.org/pdf/1411.4648#page=3) minimize a relaxation of causal assumptions and obtain a piecewise linear formula for CHSH. [Brito, Amaral and Chaves](https://doi.org/10.1103/PhysRevA.97.022111) quantify distance to local correlations. [Maquedano et al.](https://arxiv.org/abs/2602.05507) study Bell and steering tests with bounded signalling. For comparisons, specify which marginals are fixed, what may signal and whether the norm measures a change of remote input or distance to another model.

Review the [Bancal pair-versus-triple tradeoff](bancal.md#which-records-must-reveal-the-change), its equality region and the [positive-violation counterexample](cluster.md#exact-counterexample-with-a-positive-bancal-violation) separately. We have not established priority for any of them. The cluster result serves as a reproduction and a way to test a proposed universal formula.

For the [universal bound](ceiling.md), compare the section “Universal bounds” in [Jones’s manuscript source](https://github.com/stevenwarejones/forced-signaling/blob/main/paper/main.tex). His local approximation spreads an excess CHSH score equally over four settings. Bounding the distances to the original quantum table separately gives $(\sqrt2-1)/2$. Weighting by winning probability permits one common scaled reference and gives $(3\sqrt2-4)/2$. The distinction is in the choice of approximation and the comparison of the two conditional ensembles. The search of arXiv and public repositories did not establish precedence. The [qubit candidates](selection.md) are exploratory.
