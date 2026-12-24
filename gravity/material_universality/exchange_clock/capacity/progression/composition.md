# Can we compare two clocks through a third one?

19 December 2026 · [S2 protocol](README.md#one-s2-orbit-for-astrometry-and-spectroscopy) · [Primary results and signed errors](primary-composition.json) · [Correlated errors](correlated-composition.json) · [Comparison code](composition.py) · [Laboratory transfer](clock_transfer.py)

## A simplification worth testing

Imagine a small laboratory near a star. A stationary clock counts one set of changes. A moving ion supplies another. A distant observer follows the light from the laboratory. We can calculate the ion's rate relative to the distant time coordinate directly or first express it in local clock cycles and then convert those cycles.

Ratios of actual counts between matched events compose by arithmetic. The physical conjecture is stronger. **A change in the common pace of a small region leaves intact the ratios of processes within it**, for identical local preparations, negligible gradients and a fixed velocity measured by the local stationary observer. It permits different rates for different processes. It says that a common gravitational change does not also recalibrate the local law of motion.

Let $f$ be the rate of the stationary clock against a specified external time label, $v$ the ion's local speed in units of light speed, and $R(f,v)$ the moving clock's rate against that label. The conjecture gives

$$
\frac{R(f,v)}{R(f,0)}=\frac{R(1,v)}{R(1,0)}.
$$

If $R(f,0)=f$ and $R(1,v)=\sqrt{1-v^2}$, then $R(f,v)=f\sqrt{1-v^2}$. The motion law is supplied. This recovers the standard static clock expression without an extra interaction parameter. There is still a need to derive both single-process laws, the orbit and light propagation. A consistent relabeling of a history cannot prove the conjecture. The statement concerns physical changes of preparation or environment.

For the supplied S2 geometry write $A=1/f-1$ and $B=1/\sqrt{1-v^2}-1$. The inverse rate predicted by local comparison is $(1+A)(1+B)$. The alternative stellar rule gives $1+A+B+2b\sqrt{AB}$. Its difference from the product is $2b\sqrt{AB}-AB$. Even the additive case $b=0$ differs at order $AB$. With $A>0$ the square-root term starts at order $|v|$. An isotropic response differentiable in the velocity vector at rest has no such cusp. This observation is conditional on smoothness and does not by itself identify the product law.

## Primary S2 data

Using the [Do et al. observations](https://authors.library.caltech.edu/records/sgk8r-c8d85), each model fits 40 early position pairs and 96 early spectra. It then predicts five later positions and 19 spectra with the same history and instrument calibration. All eight use the same supplied alternating orbital dynamics and light path. The clock substitution changes emission. The comparison allows a separate early refit per law, with no calibration to the withheld data.

The first 128 blocks for each of the four pairs are complete. Each law has 4,096 resolved perturbations. Each uses 2,048 to estimate the error covariance and the other 2,048 to score the measured error. A joint tail below 0.05 fails. This is a measure of compatibility with the reported errors and the simulation assumptions. It gives no probability that a model is true.

| Rate choice | Sky tail | Spectral tail | Joint tail | Largest spectral change after refit against product, km/s |
|---|---:|---:|---:|---:|
| Product | 0.9444 | 0.6159 | 0.6237 | 0 |
| Omit both clock terms | 0.8829 | 0.0229 | 0.0088 | 205.65 |
| Add inverse slowdowns | 0.9444 | 0.6159 | 0.6232 | 0.0240 |
| b = +0.25 | 0.9209 | 0.4919 | 0.6013 | 50.54 |
| b = −0.25 | 0.9507 | 0.5325 | 0.4719 | 49.77 |
| b = +0.50 | 0.8760 | 0.2474 | 0.4012 | 101.94 |
| b = −0.50 | 0.9444 | 0.3148 | 0.2050 | 98.72 |
| b = +1 | 0.6633 | 0.0181 | 0.0278 | 207.31 |

The last row has an unweighted spectral RMS of 61.62 km/s against 88.95 km/s for the product. It still fails the covariance-weighted spectral and joint tests. Preserve the signed residuals and the original criterion. The conditional 95% simulation intervals on the joint tails are 0.6021–0.6446 for the product, 0.6016–0.6441 for addition, 0.0048–0.0133 for omission and 0.0207–0.0354 for b = +1.

On the same fitted geometric orbit the maximum addition versus product difference is 0.0320 km/s. After refitting, the maximum difference is 0.0240 km/s and the distance between the two forecast vectors in the geometric covariance metric is 0.000785. The smallest reported individual spectral error is 13 km/s. The present comparison has very little leverage on the distinction. The different Monte Carlo seeds and implementation in the [earlier study](../../../../../synthesis/relativity/parity/results.md) should be kept separate. Neither result decides the gravitational and kinematic contributions individually.

With the [spatially correlated position errors](correlated-composition.json) all 1,024 perturbations per law resolve on D1. The error model uses a correlation amplitude of 0.55 and a 28 mas scale. The product and addition each give a joint tail of 0.6472 with a maximum spectral difference of 0.0261 km/s. Omission gives 0.0331, with a conditional 95% simulation interval of 0.0180–0.0503 that just crosses the cutoff. The b = +1 joint result changes to 0.0994 while spectra alone still give 0.0370. Its stellar rejection is sensitive to the position error model. The two laboratory failures remain.

Both panels use the authors’ exclusion of a position affected by confusion near the centre. The earlier correlated analysis failed when that position was restored. The new scores cannot supersede the full assessment across the flagged observation and eight frame alternatives. The original four full reductions and [combined review](review.json) remain in the queue.

The maximum change under the [consistent relabeling of events](README.md#one-s2-orbit-for-astrometry-and-spectroscopy) is now bounded by 1.34 × 10⁻¹⁰ km/s across the eight primary fits and their resolved perturbations. At the original product fit, substituting the emission conversion at reception changes a prediction by as much as 592.15 km/s. This checks how a single history is read at two different events. All the competing clock laws pass this identity.

## Can one rule also describe a moving ion?

The [beam measurements and their calibrations](../beam.md#two-different-experiments-with-lithium-7-ions) are independent of S2. They were already known to this project. This is a retrospective transfer with no adjustment of the eight laws. The fast and slow settings at [Heidelberg](https://www.nature.com/articles/nphys778) use the same lithium transition at 0.064 and 0.030 times light speed. [Darmstadt, Table I](https://arxiv.org/pdf/1409.7951#page=4) compares two transitions near 0.338 times light speed with measured rest frequencies.

Assume a static spherical Earth, zero potential at infinity and $U=9.80\times6371000/c^2$, hence $A=(1-2U)^{-1/2}-1=6.947\times10^{-10}$. Assume the same emission rule for both optical transitions, ordinary light wavefronts and velocity addition, with no further acceleration dependence. The geometric mean of the opposing laser frequencies cancels the longitudinal Doppler factors up to the conventional Lorentz factor. Multiply the moving rate by that factor and divide by the stationary rate. This leaves

$$
G(B)=\frac{(1+A)(1+B)}{1+A+B+\eta AB+2b\sqrt{AB}}.
$$

Use $\eta=0$ for the candidate family. The product has $\eta=1$ and $b=0$. The prediction is $10^9[G(B_1)/G(B_0)-1]$ in parts per billion (ppb). For omission take $G=1+B$. The measured signs are fast relative to slow. Signed errors are prediction minus measurement. The nominal propagation of the reported errors assumes zero correlation.

| Laboratory | Measured, ppb | Product | Addition | b = +0.25 | b = −0.25 |
|---|---:|---:|---:|---:|---:|
| Heidelberg | −0.15371 ± 0.26687 | 0 | +0.00111 | −316.56 | +316.56 |
| Darmstadt | +1.47448 ± 2.30031 | 0 | +0.04098 | −3104.87 | +3104.97 |

Both simple laws survive. Each of the four nonzero coefficients that passed primary S2 fails at both laboratories. The same holds for +1 and omission. For the candidate family, inverting each reading at two quoted errors gives [−0.00029924, +0.00054379] and [−0.00048585, +0.00025501]. Their overlap is **[−0.00029924, +0.00025501]**. This is an intersection of conditional tolerances. It has no assigned joint confidence level. [All eight predictions, signed errors and sensitivity summary](lithium-composition.json)

The classifications persist across the sampled correlations −0.5, 0 and +0.5, the two Heidelberg speed roundings (each varied by ±0.0005 or zero), half to double the nominal external load and collinear shifts of the rapidity in the anomalous response by −0.000002, zero and +0.000002. These are sensitivity checks. The laboratories did not vary gravity directly. Choosing a local zero that sets $A=0$ makes every member of the candidate family agree here. A different load source, velocity convention, transition response or propagation law needs its own calculation. In particular these data do not establish an absolute gravitational potential.

## What this suggests for the next physical model

Use one local increment of progress for all internal processes that share the same environment. A candidate equation for an isolated small region with state $X$ is $dX/dt=F(X)K(X)$, $F>0$. The vector $K$ determines which changes occur together. The scalar $F$ sets the common pace. Dividing by the evolution of a monotone local counter removes $F$ from the internal trajectory. This gives a concrete test for proposed capacity effects. A change to a local phase ratio or to the state left behind after a pulse needs a change of state or relative dynamics. A common slowing alone cannot do it.

The harder step is to couple neighbouring regions. Derive a single exchange law that transports energy and phase and fixes both the relative stationary clock rate and the acceleration of matter. Test its predicted trajectory and redshift on the same withheld data. A common rescaling of the whole universe remains a choice of label. A relative pace across regions acquires content through the exchanged signal. Keep local motion and the reception event explicit.

### A possible discriminator between the two survivors

The [existing clock and fall calculation](../../../../../foundations/five_dimensional_model/clock_and_fall/README.md) already assumes that a closed body's inertia equals its rest energy divided by $c^2$. Apply its action prescription to **both** surviving rates. Suppose the same accumulated progress governs a free particle's action $S=-mc^2\int R\,dt$ and its propagation phase $S/\hbar$. These are extra physical assumptions. The S2 fits above changed only the clock.

Work in a small nearly uniform patch, use stationary local seconds $ds=f\,dt$ and let $w=cv$ be the speed measured using those seconds and local rulers. The action per local second is $L_s=-mc^2 R/f$. The product gives $R/f=\sqrt{1-v^2}$. Addition gives $R/f=1/(1+fB)$. Since $B=v^2/2+O(v^4)$, the respective slow-motion expansions are

$$
L_{s,\mathrm{product}}=-mc^2+\tfrac12 m w^2+O(mw^4/c^2),\qquad
L_{s,\mathrm{add}}=-mc^2+\tfrac12 m f w^2+O(mw^4/c^2).
$$

Thus addition predicts a local inertial mass $mf$ for rest energy $mc^2$. The product preserves the original equality for every $f$. Renaming the common mass parameter changes both coefficients together. This gives a reason to prefer the product **if** the same progress must govern a clock and its resistance to acceleration. It does not empirically select a law. An independent kinetic term, or a rule applying only to the internal transition, would change this conclusion.

The next comparison should derive the trajectory from each action before fitting the early data. Keep the same independently specified spatial rulers and light path. For a matter interferometer also include laser and separation phases in the recorded signal, as in the [phase decomposition for a laboratory mass source](https://link.springer.com/article/10.1007/s10714-022-03012-4). The [Stanford timing study](../../../../../foundations/five_dimensional_model/clock_and_fall/ring/timing/README.md) gives adverse observations to retain. These are proposed checks. No alternative trajectory or interferometer fit is scored here.

## Reproduction and follow-up

[Jobs, parent revisions and failed attempts](composition-runs.json) · [Original studies](studies.json) · [S2 expected inputs](composition.py) · [Two laboratory ratios](clock_transfer.py)

The primary reduction passed six checks on Brain. The first reporting attempt misread covariance metadata as a score. Its two waiting companions were cancelled and all three summaries now select the three measured scores explicitly. The saved orbit fits are unchanged. The D2 transfer passed twelve checks. A failed earlier test compared two slightly different Earth inputs after converting through a rounded clock fraction. The correction supplies identical representable inputs for that comparison and independently checks the original small load with 48-digit arithmetic. The prediction code is unchanged.

Fetch accepted results through the shared scheduler. The correlated summary passed six checks on D1. The flagged summary is waiting for complete parent blocks. Use the original four stellar reductions and the seven-study review for the final assessment. The compact records omit simulation covariance arrays or individual sensitivity trials. The receipts identify the full scheduler files. These diagnostics leave the measurement register unchanged.

```sh
python3 -S -m rip_queue.client studies
python3 -S -m rip_queue.client fetch 53cddaa7a49c404c8ca614099f847250
python3 -S -m rip_queue.client fetch 47a2d367c0f248798c38216c25f7fa0f
python3 -S -m rip_queue.client fetch a9b66a57bd2845dab0a0701724da8c7d
python3 -S -m rip_queue.client fetch 294552f9d1be419795c57f89ca0e5c25
python3 -S -m rip_queue.client fetch db2454bd5126460ab6195cdeefc585c2
```
