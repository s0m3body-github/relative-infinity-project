# Can the apparatus keep its phase reference while measuring?

**Relative Infinity™ · 25 December 2026 UTC · Internal numerical assessment**

In this model the answer depends on what the observer needs to retain. The sign was recoverable on a second shot with two of the three tested inertias, including after a wait of 24 model units. The strict matching rule derived for identical copies could already fail. The lightest reference failed seven second-shot momentum checks. Its reuse remains unresolved.

The most revealing control concerns a right angle. At a known offset of $+90^\circ$ the two preparations had equal zero initial projection, yet the oscillator later distinguished them. Uncertainty between $+90^\circ$ and $-90^\circ$ makes a single shot exactly ambiguous. A shared calibration resolved that ambiguity on the tested grid.

[Hidden reversal and exact accuracy](reference-record.md) · [Frozen dynamics](rotor-forecast.md) · [Results and signed balances](rotor_results.json) · [119 job receipts](rotor_jobs.csv) · [Follow-up forecast](orthogonal-forecast.md) · [Four-corner check](orthogonal_results.json)

**Reversal controls.** All fourteen interior preparations were evolved with positive $g$, angle $\pi$ and $b=0$. Each reproduced the corresponding archived opposite-sign oscillator and centroid traces within $3.82\times10^{-16}$. At $b=1$ the simultaneous half-turn and sign transformation also preserved the maximum angular excursion. The combined discrepancies on the three grids were below $1.11\times10^{-14}$. At $p=1/2$, zero offset and zero projected current coupling, the two incident vectors are eigenvectors of $Y$. The unprojected dynamics preserve each one-component eigenspace and the torque vanishes. The $b=16$ test found excursions below $1.84\times10^{-15}$.

## What is allowed to move

Keep the actuator, matter, real field and oscillator of the [selective detector](closed-record.md), including the reaction on the field. At every spatial point set a relative angle $\phi$ and its conjugate angular momentum $\ell$. A uniform initial offset with $\ell=0$ is a preparation assumption. Take inverse inertia $b$ constant in each experiment. There is no restoring force, damping, thermal noise or transport of orientation between neighbours. One successful trajectory cannot give a material lifetime.

Write $B(\phi)=e^{iP\phi}Ye^{-iP\phi}$ where $P$ projects onto component two. In the interaction energy $gf^2R$ take $R=-2\operatorname{Im}(u^\dagger Bv)$. Adding $b\ell^2/2$ gives $\dot\phi=b\ell$ and $\dot\ell=-gf^2R_\phi$. The Fourier implementation obtains the torque from exchange of component-two density. The finite-difference implementation directly differentiates the coupling. Both use RK4. Their agreement tests two spatial evolutions with a common time scheme.

**Conservation checks.** Write $n_2=|u_2|^2+|v_2|^2$ and $J_2=|u_2|^2-|v_2|^2$. The material equations give

$$
\partial_t n_2+\partial_x J_2
=2gf^2\operatorname{Re}\!\left(u_2^*(Bv)_2-v_2^*(Bu)_2\right)
=-gf^2R_\phi=\dot\ell .
$$

Thus $\int(\ell-n_2)\,dx$ is constant on the periodic line. The rotor power $b\ell\dot\ell$ cancels $gf^2R_\phi\dot\phi$ in the interaction. The matter impulse contains $-gf^2R_\phi\phi_x$ in addition to the earlier field-gradient force. The new term in total translation momentum is $-\int\ell\phi_x\,dx$. Its derivative cancels that extra material force after spatial integration. These identities assume regular solutions. The checks concern canonical momentum of the model. Mechanical support of a real array remains open.

**Conditional time bound.** Let $\rho=\|u\|^2+\|v\|^2$. Since $\|B_\phi\|=1$, $|R_\phi|\le2\|u\|\|v\|\le\rho$. Integrating the rotor law twice gives a sufficient bound at each point,

$$
|\phi(t)-\phi(0)|\le bt|\ell(0)|+b|g|\int_0^t(t-s)f(s)^2\rho(s)\,ds.
$$

If the rotors start at rest and $f^2\rho\le M$ everywhere over the time of interest, angular drift stays below $\delta$ for $t<\sqrt{2\delta/(b|g|M)}$ when the denominator is positive. For a reused rotor the initial momentum matters even in the dark. A uniform physical bound on $M$ needs independent support. This is a sufficient angular criterion, separate from the accuracy of the sign decision.

## Alignment at the start of one shot

Fix $p=1/2$, $\lambda=1/3$, $g=1/2$ and $b=1$. At $x=1$ the receiver uses only oscillator displacement $q$ and velocity $s$, with error $10^{-6}$ in each. Test every implemented positive-sign offset against every negative-sign offset on each nested grid. The finest centre is Fourier 128. For each trace allow four times its largest deviation from Fourier 64 and finite differences 64 plus $10^{-10}$. A separation must exceed $2\times10^{-6}$ after both allowances. This is a sensitivity test at samples spaced by 1/8 from 2 to 6.

| Outer offset added to the grid | Weakest uncalibrated signed peak | First separation of every opposite-sign pair | With a fresh positive calibration at the same offset |
|---|---:|---:|---:|
| 0 | −0.01493076 | 2.375 | 2.375 |
| ±22.5° | −0.01365779 | 2.375 | 2.375 |
| ±45° | −0.01038530 | 2.375 | 2.375 |
| ±67.5° | −0.00560117 | 2.375 | 2.375 |
| $\pm127\pi/256$ (about ±89.3°) | −0.00017943 | 2.75 | 2.75 |
| ±90° | Within $2\times10^{-16}$ of zero | Exact ambiguity | 3.25 |

The peaks in the first five rows are velocity differences at 5.5, positive minus negative. The zero-offset edge occupations $j=1,7$ both resolved at 2.375. The discrete comparison leaves intermediate angles untested. The 45° prediction passed. The larger successes are exploratory.

**Why the ambiguity is exact.** Flip the material sign by the diagonal phase transformation in the [binary proof](reference-record.md). Shift every rotor angle by $\pi$ without changing $\ell$. This transforms $B$ and $B_\phi$ to their negatives, so the scalar reaction and torque agree for the two transformed histories. Uniqueness gives the same complete oscillator record. Thus any allowed initial angle set containing two antipodal orientations defeats worst-case single-shot sign identification. An arc of half-width $\pi/2$ already does this at its endpoints. This is a worst-case statement. A prior assigning no probability to those endpoints can give a different average accuracy.

For an arbitrary orientation distribution $\mu$ independent of the fair sign, the accuracy is bounded above by $(1+\mathrm{TV}(\mu,\mu_\pi))/2$, where $\mu_\pi$ is the half-turn shift. Indeed, the two signs use the same observation channel on those two input distributions. Any decision event has probability difference bounded by their total variation. Uniform orientation on the circle therefore gives chance accuracy even with arbitrary observation time. For a calibrated pair the same unknown offset must explain both records. In the fresh-copy experiment a positive test repeats its calibration exactly. On the eleven tested offsets the smallest fixed-offset separation after allowances was $2.66658\times10^{-5}$, sufficient even for direct matching of noisy copies. This calibration assumes identical initial angle and momentum on both copies.

## How can a known right angle work?

For either sign the initial expectation $2h\cos\phi$ vanishes at $+\pi/2$. This tests one initial bilinear. It does not impose equality of its derivatives under evolution. The known right-angle split prompted a [second registration](public_orthogonal_push.json). Reuse the known corner, add the other three, and compare with a doubled time resolution on Fourier 64 for all four. Keep the same error rule over all four methods.

| Projected current $\lambda$ | Inverse inertia $b$ | Signed peak in the fine oscillator signal | First qualifying sample |
|---|---:|---:|---:|
| 0 | 0 | $+5.55\times10^{-17}$ | None |
| 0 | 1 | $-1.46\times10^{-16}$ | None |
| 1/3 | 0 | $-2.69517\times10^{-5}$ in displacement at 6 | 3.25 |
| 1/3 | 1 | $-2.66845\times10^{-5}$ in displacement at 5.5 | 3.25 |

At $\lambda=0$ component interchange $X$ and rotor reflection $(\phi,\ell)\mapsto(\pi-\phi,-\ell)$ preserve the equations since $X B(\phi) X=B(\pi-\phi)$. Interchange swaps these balanced incident vectors. Reflection fixes the prepared right angle and zero momentum. The equality follows for the entire oscillator trace. With a projected interaction on component two this interchange generally fails. At the specified nonzero coupling the dynamics resolve the sign even with a stationary reference. The data establish sufficiency at these inputs. Other interactions could also break the symmetry.

The [26 new evolutions and reduction](orthogonal_jobs.csv) passed all 24 focused checks. No balance or tap failed. Calling a fixed right angle unobservable on the strength of the initial expectation alone would have lost this effect.

## Can one reference survive a second shot?

Here the reference keeps its actual local state. Start with a positive calibration, hidden orientation zero or $\pi$, and initially stationary rotors. At 6, remove the other components. Allow free rotation for 0 or 24, then put in fresh matter of either sign and fresh driving and receiving fields and oscillators. Each new trajectory carries the full inherited $\phi,\ell$ arrays. Replacing the other systems is external. For example, on the $b=16$, initial zero-angle, positive test after gap 24, the net replacement changes model energy by $+7.51865\times10^{-7}$ and momentum by $-1.89328\times10^{-7}$. Net replacement energy alone cannot price preparing the fresh actuator. The observed charge, joint quantity and rotor energy changes are also stored per branch.

For both $b=1$ and $b=16$ the first shot identified the oriented record by 2.375, before the first sampled 22.5° excursion. Both hidden initial orientations and both test signs then gave the following comparisons. The full decoder uses the entire calibration and a prefix of the second shot. Distance matching uses the largest absolute difference of the two late records through the end of the second shot. Bounds include read error and both numerical allowances.

| $b$ | Wait | First test time with full records | Largest upper bound for matching signs | Smallest lower bound for opposite signs |
|---:|---:|---:|---:|---:|
| 1 | 0 | 2.375 | 0.000002544 | 0.01492854 |
| 1 | 24 | 2.375 | 0.000004289 | 0.01492673 |
| 16 | 0 | 2.375 | 0.000013561 | 0.01491541 |
| 16 | 24 | 2.375 | 0.000284571 | 0.01452798 |

A single threshold of 0.001 lies inside every displayed interval. This illustrative selection uses the outcomes. The prespecified threshold near $2.02\times10^{-6}$ had no worst-case guarantee in these four conditions. At $b=16$ and wait 24 the lower bounds for the two positive tests already exceed that small threshold. The earlier identical-copy rule can be wrong even when a wider threshold or the full record still suffices.

**Angular lifetime and usable record differ.** For $b=1$ none of the histories exceeds 0.018 radians of sampled motion through the last observation, including the time-36 endpoint. For $b=16$, zero initial angle, gap 24 and opposite test sign, the first possible and definite sampled crossings coincide at 33.375 for $\pi/8$ and at 36 for $\pi/2$. The peak was 1.62277 radians with estimated allowance 0.000495. The test starts at 30 and its prefix already resolved the sign at 2.375 into the shot. Later rotation cannot undo an earlier stored reading. The detector model assumes access to that trace. It contains no irreversible memory. Only the two stated waits and a single reuse were tested.

**A failed physical check.** At $b=256$ the first-shot negative effective branch crossed $\pi/8$ at 3.875 and $\pi/2$ at 4.5. Seven of the eight second shots failed momentum and material impulse on the fine grid. Four also failed the fixed-position splitting check. For the effective negative calibration and positive test after gap 24 the signed momentum residual reached +3.40060539 at 4.625 despite an energy residual of about $-5.73\times10^{-11}$. The original [22 checks](rotor_results.json) passed and the physical comparison remains flagged. Its nominal decoder times cannot support a reuse claim.

[Equations and solver](rotor.py) · [Scoring rules](rotor_score.py) · [Right-angle cross-check](orthogonal.py) · [Full simulator regression](rotor_regression.json) · [Validation register](validation.md)

## Why the light reference fails

This is a retrospective diagnosis of a numerical objection. For continuous translation, the integral of a periodic energy density remains unchanged. On the finite Fourier grid take the same skew first derivative $D$ as the solver. The generator of the sampled translation is the measured canonical momentum $P_D$. Hamilton's equations give

$$
\dot P_D = \left.\frac{d}{d\eta}H_D(y+\eta Dy)\right|_{\eta=0}
$$

for the spatial discretization before time integration. Here $y$ includes both matter directions and every canonical field. The derivative of the quadratic terms sums to zero by skew symmetry and commutation of the periodic derivatives. The derivative of the nonlinear part need not vanish. In particular the discrete direction applied to the coupling gives $g[2f(Df)R+f^2(\delta_{u,v}R+R_\phi D\phi)]$. Its sum need not equal the sum of $D(gf^2R)$ because the sampled derivative lacks the continuum product and chain rules.

We integrated the three nonlinear contributions independently of the endpoint momentum, storing both signs, both waits, the original failed branches and a $b=16$ control. Each calibration was propagated once per grid and initial sign. The same saved reference state fed all four subsequent tests in that group. The [full record](rotor_balance_results.json) retains component integrals and differences at every sample. The following example uses $b=256$, effective negative calibration, wait 24 and a positive test.

| Cells per unit | First momentum miss | Signed peak | Integrated nonlinear derivative there | Coupling contribution there | Largest absolute unexplained remainder |
|---:|---:|---:|---:|---:|---:|
| 64 | 0.500 | −1.32254873 | −1.32254873 | −1.32254859 | $2.28\times10^{-8}$ |
| 128 | 0.625 | +3.40060539 | +3.40060540 | +3.40060531 | $3.62\times10^{-9}$ |
| 256 | 0.875 | +2.59793979 | +2.59793979 | +2.59793981 | $2.72\times10^{-10}$ |

The signed peak and its time vary with the grid. The sampled interaction accounts for almost the entire defect. The same seven second-shot choices still fail on each of the three grids. At 256 cells, the late positive test in the table changes its oscillator record by as much as 0.000774905 relative to the old 128 solution, much larger than the allowed per-coordinate error. The $b=16$ comparison at 128 retains all eight passes. A small remainder in the derivative identity cannot turn the large momentum defect into physical momentum transfer.

One strict **replay check failed** for the 128-cell example above. The original signed peak was +3.400605392716328 on Brain. The split replay using a saved reference state on D2 gave +3.400605393737563. This exceeded the comparison tolerance of $10^{-9}$ while the oscillator changed by $2.81\times10^{-13}$ or less. The precise source of this smaller replay difference remains open. All 25 software checks passed. The [41-job diagnostic](rotor_balance_jobs.csv) keeps its gap verdict. [Derivative calculation](rotor_balance.py) · [Regression tests](test_rotor_balance.py)

No measured laboratory lifetime follows from these calculations. In particular the proof of binary orientation blindness still applies to an unknown balanced half-turn even when a numerical solver resolves a particular fixed-angle signal.
