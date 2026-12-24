# Can one Double Pulsar orbit explain two clocks and the light we receive?

**Worker replay complete.** [All 218 jobs verified](handoff.md). The [next study](../action/README.md) derives the leading comparable-mass terms and tests the correlated clock and deformation contours. Keep the original rectangular tests below as separate controls.

**17 December 2026.** A single rotating source model can account for the principal published timing quantities of PSR J0737−3039A/B and two eclipse campaigns, conditional on several relativistic inputs. The strongest test is the combination of spin and orbital decay. Dropping either angular term can leave decay within one quoted error while the predicted spin rate falls below both eclipse campaigns. The current material model cannot yet supply all of the required orbital corrections from its own local laws.

[Sources, incompatible measurements and decision](evidence.md) · [Local orbit results](../../../build/double-parity/local-orbit.json) · [Calibration sweep](../../../build/double-parity/local-transfer-32768.json) · [Reference and omissions](../../../build/double-parity/reference.json)

![Measurements and conditional ranges for the inclination and spin of the Double Pulsar](../../../build/double-parity/intervals.svg)

## A concrete common state

Use the [previously defined concentric shells](../motion/rotation.md), with one angular velocity relative to axes at infinity. A worked example uses supporting pressure, a smooth density profile and an areal radius of 12 km. The projected orbit of A, periastron advance and logarithmic Shapiro shape use the middle of the overlap of the two published timing bands. Leave the clock modulation, decay and B's spin rate out of the fit. The reference uses the same timing controls and $I_A=1.28\times10^{38}$ kg m² as in [Hu et al., §4.2](https://arxiv.org/pdf/2209.11798#page=7). With the same inertia and the full corrections, both calculations give the same leading timing formulas by construction.

| Reading | Observation | Shell calculation | GR reference | Shell residual in quoted errors | GR residual |
|---|---:|---:|---:|---:|---:|
| Projected B axis, s | 1.5161(16) | 1.516237 | 1.516233 | +0.086 | +0.083 |
| Einstein delay of A, μs | 384.045(94) | 383.99648 | 383.99606 | −0.516 | −0.521 |
| Shapiro range, long series, μs | 6.162(21) | 6.15130 | 6.15128 | −0.510 | −0.511 |
| Same range, trimmed MeerKAT, μs | 6.163(16) | 6.15130 | 6.15128 | −0.731 | −0.733 |
| Intrinsic period change, 10⁻¹² s/s | −1.247752(79) | −1.24780424 | −1.24779762 | −0.661 | −0.577 |
| B precession, Breton, °/yr | 4.77 (+0.66/−0.65) | 5.07403 | 5.07401 | +0.461 | +0.461 |
| Same spin, Lower hierarchical | 5.16 (+0.32/−0.34) | 5.07403 | 5.07401 | −0.253 | −0.253 |
| Same spin, subband sensitivity | 5.31 (+0.42/−0.41) | 5.07403 | 5.07401 | −0.576 | −0.576 |
| Same spin, iterative sensitivity | 5.27 (+0.07/−0.08) | 5.07403 | 5.07401 | **−2.450** | **−2.450** |

The shell solution has apparent masses 1.33819456 and 1.24887010 solar masses, $I_A/10^{38}=1.425185$, and absolute tilt 0.64423°. The same model yields 258.97826 μs from potential and 125.01822 μs from motion. The primary evidence is the measured sum. Neither contribution alone is remotely adequate. The spin measurement comes through a different physical process, the changing occultation of pulses by B's plasma. It tests a part of the dynamics that the orbital decay barely constrains.

This is a compatibility test using published fit parameters. Several readings share arrivals and fitted corrections. The selection of channels and the new interval comparisons were made with the measurements known. There is no independent trial count or joint significance claim. A signed residual is prediction minus observation divided by the uncertainty on that side. Require each primary target to lie within two quoted errors. The tighter iterative fit and several original tilt reductions remain adverse for **both** calculations. The untrimmed MeerKAT range is unresolved. [Why the decisions differ by measurement](evidence.md)

## Objective state and observation rule

**Material.** Start with a nearly aligned spin of A at 44.05406864196281 Hz, masses, concentric shell radii and a prescribed enclosed mass profile. The [finite solver](../motion/rotation.py) moves angular momentum through neighbouring gaps. Each layer contributes inertia times its rotation relative to the local frame. The load uses proper energy and tangential support stress divided by the local lapse. Compare the earlier controls without the pressure and without the lapse factor. A regular centre and a quiet exterior fix the angular flux. Iterate the orbital mass and the resulting moment of inertia to a change below $10^{-11}$ in units of $10^{38}$ kg m². This does not derive a neutron-star equation of state.

**Orbit.** Work in the barycentric timing convention. Write $T=GM/c^3$, $n=2\pi/P$, $\beta=(nT)^{1/3}$, $a=m_A/M$, $b=1-a$, $D=1-e^2$. The relative leading orbit has eccentric anomaly $u$ with $nt=u-e\sin u$ from periastron. One state has one $\beta,b,i,I_A$ across every readout. Invert the projected light time $x_A$ and measured advance $k=\dot\omega/n$ together. The projection used is $nx_A=\beta b\sin i/[1+(3-ab/3)\beta^2]$. It predicts $x_B=x_Aa/b$. The bracket, the point-mass advance $k_0(1+f\beta^2)$ with $k_0=3\beta^2/D$, and $f$ in [Kramer et al., Eqs. 9–19](https://arxiv.org/pdf/2112.06795#page=15) are explicit orbital assumptions. The leading advance itself still requires a general two-body derivation.

**One reciprocal spin interaction.** Let $c_J$ multiply transport due to the other body's mass current, and $g$ multiply the geodetic rotation. Postulate an orbit-averaged spin Hamiltonian $\boldsymbol\Omega_A\cdot\mathbf S_A+\boldsymbol\Omega_B\cdot\mathbf S_B$. Transfer the weak coefficients into this strong binary with no new dependence on binding. The assumed rates along the orbital axis are

$$
\Omega_A/n={\beta^2 b(4ac_J+3bg)\over 2D},\qquad
\Omega_B/n={\beta^2 a(4bc_J+3ag)\over 2D}.
$$

At fixed semi-major axis $\Omega_A\propto L^{-2}$, where $L=ab T^2 c^5\sqrt{D}/(G\beta)$. Differentiating the aligned spin term with respect to the orbital angular momentum gives the extra apsidal advance $k_{\rm spin}=-2(\Omega_A/n)S_A/L$ with $S_A=2\pi\nu I_A$. Neglect B's back reaction and A's transverse spin at this precision. For $c_J=g=1$ the result reproduces the GR spin term algebraically. Thus the spin of B and the back reaction on the orbit share a coupling. The comparable-mass continuation and the Hamiltonian are hypotheses. The test does not derive them from the static shell.

**Clocks and propagation.** Use the leading proper rate of A, $1-U_B/c^2-v_A^2/(2c^2)$, with positive $U_B$. Subtract the orbit mean because the pulsar's constant frequency is fitted. The accumulated deficit against barycentric time is $\gamma\sin u$ with $\gamma=(e/n)\beta^2(b+b^2)$. The light path supplies a logarithmic Shapiro delay with range $Tb$ and shape $\sin i$. The range check in the numerical orbit simply re-extracts the coefficient from two idealized rays. It is an algebraic control. Aberration, dispersion, eclipse masking, retardation, higher-order light propagation and the fitted clock corrections remain in the published reduction. A full forward simulation to the telescopes remains open.

**Outgoing work.** Assume an isolated adiabatic orbit and the [directional stress coefficient](../../../gravity/compact_binary/strong_fall/moving_shell/stress/exchange.py) $1/5$. Integrating the square of the third time derivative of the trace-free moment gives

$$
\dot P_Q=-{192\pi\over5}\beta^5 ab(1+73e^2/24+37e^4/96)D^{-7/2}.
$$

The complete comparison adds $+0.000023 I_{38}$ for the loss of spin energy and $-0.0000175$ for the next radiation term, in units of $10^{-12}$. Both are [published approximations for this binary](https://arxiv.org/pdf/2112.06795#page=16) used near its measured state. Their mass dependence and their remaining theory uncertainties are not independently predicted here. [Orbit solver](orbit.py) · [Independent phase integration](study.py)

## What changes under the controls?

* **Earth to stellar spin.** Use the [corrected GP-B north–south drift](../../../gravity/orbits/geodetic/README.md) at 1.96 errors and the [GP-B west–east and 14-day LARES-2/LAGEOS windows](../motion/rotation.md) with their original budgets. The allowed scales are $0.993632\le g\le1.004488$ and $0.996113\le c_J\le1.003279$. This assumes the Earth calibrations transfer to these two terms separately. For any $0\le I_{38}\le4$, the two-axis error boxes, either inclination branch in the inclusive envelope and the weak orbital branch $\beta<0.01$, one obtains **5.04387–5.09807°/yr**. This encloses the 108 tested interiors and does not require their density law. For the proof, the axes bound $a$ between 0.51671 and 0.51777 and $\beta$ between 0.00208236 and 0.00209022. Over this domain $0<f<10$ and $|k_{\rm spin}|/k_0<0.000091$. Bound $\Omega_B/\dot\omega$ using $a[4(1-a)c_J+3ag]/6$ divided by $1+f\beta^2+k_{\rm spin}/k_0$. The numerator increases with $a$. The iterative lower edge is 5.110. Even the most favourable transport needs a current multiplier at least 1.0075 to reach it. This is a conditional exclusion with the stated corrections and error boxes.
* **Remove either angular term and solve again.** At the reference inertia the spin predictions fall to 2.261 or 2.813°/yr. The decay residuals remain +0.08 or −0.12 quoted errors. A test of decay alone would miss both faults.
* **Stellar uncertainty.** Three load laws, four profiles and nine radii from 10 to 14 km give 108 solutions. All pass the primary targets at the common calibration and separately when anchored to each campaign's axis, shape and advance. The central axes do fail across campaigns at +3.45 and −3.30 errors. The common state spends −1.696 and +1.682 errors on those axes. No material law is selected.
* **Vary the calibration.** For each structure use 128 corners in projected axis, advance, log shape, period, eccentricity, current and geodetic transport plus one nominal state. All **13,932** samples meet the main targets with the full corrections. None meet the iterative eclipse interval as well. Removing the mass-function correction, second point-mass advance and higher-order radiation term together while retaining spin gives **13,759** passes. All 173 misses are in decay for uniform-density profiles. The 14 km bare case passes 65/129, the 13.5 km supported case 89/129 and the 14 km supported case 60/129. The last misses even at the common centre by −2.040 errors. Keep that adverse control. The calculation does not identify which correction is required individually.
* **Drop both timing shapes.** Use the inclusive 0.01–2.90° geometry interval. With the projected A orbit and advance still fixed, solve for allowed angles using the remaining targets. The Einstein delay limits the upper edge to 1.84814–1.87142° across the samples. This retains part of the Rickett interval. The exact tilt and its sign remain unidentifiable from these targets alone. The corner count here includes repeated states after dropping shape. The inference still depends on the timing model used to extract the clock.
* **Try a common change to one coefficient.** Holding fitted states and reductions fixed, the intersection over the sampled corners allows 0.999491–1.000878 times the potential contribution to the Einstein delay, or 0.9998641–1.0000416 times the leading quadrupole flux. These are one-at-a-time sufficient ranges for retaining every sampled pass. They are neither global physical bounds nor statistical intervals.

## Numerical checks and scope

The local [4096-shell sensitivity run](../../../build/double-parity/local-transfer-4096.json) and the [32768-shell run](../../../build/double-parity/local-transfer-32768.json) agree on the counts. In the first study, 64, 512, 4096 and 32768 shells were replayed. The largest last-step change in $I_{38}$ is $7.90\times10^{-8}$. The 32768-point anomaly integral differs from the clock formula by at most $5.89\times10^{-7}$ μs and from the leading period formula by $4.45\times10^{-16}$ in scaled units. The [corner study](transfer.py) interpolates inertia at five masses and checks four interlaced masses for each star. The maximum check difference is $5.18\times10^{-14}$ in $I_{38}$. There is no extrapolation. Monotonicity is checked at 33 angles, then the numerical crossing bracket is less than $4.21\times10^{-11}$ degrees wide. Calibration endpoints use $10^{-7}$ of a quoted error as floating point slack. These are numerical checks. Unobserved interior extrema and the physical approximations carry separate uncertainty.

The two original parity reports still match [their archived hashes](../parity/baseline.json). In the literal GR/SR case selection there are 33 direct passes, eight credited to other mechanisms and seven passed components per preparation. The Brown calibration of the frozen J0651 quarter is open. The [ideal](../../../build/double-parity/register-ideal.json) and [stage-survival](../../../build/double-parity/register-stage-survival.json) audit lists keep all 41 whole cases pending a single-law replay. The new comparison adds no automatic parity credit. The next physical step is to derive a comparable-mass moving interaction from the same material work and compare its apsidal and clock terms against these fixed targets. The next observational step is the [time-dependent eclipse geometry](evidence.md#spin-measurements-and-the-eclipse-conflict).

## Reproduction

Run at the repository root. The earlier simulator discrepancies give exit status 1 from the measurement and parity commands. Preserve both preparations.

~~~sh
mkdir -p build/double-parity
export OPENBLAS_NUM_THREADS=1 NUMBA_NUM_THREADS=1
py=build/lunar-rotation/env/bin/python
"$py" -B -m unittest synthesis.relativity.double.test_orbit synthesis.relativity.double.test_study synthesis.relativity.double.test_transfer synthesis.relativity.double.test_queue
python3 -S -m unittest simulator.test_directional_stress simulator.test_strong_fall simulator.test_moving_shell
python3 -m unittest discover -s simulator -t .
for p in ideal stage-survival; do
    python3 -S -m simulator parity --preparation "$p" --json > "build/double-parity/parity-$p.json" || test $? = 1
    python3 -S -m simulator check --preparation "$p" --table > "build/double-parity/$p.txt" || test $? = 1
done
python3 -S -m synthesis.relativity.double.review
"$py" -B -m synthesis.relativity.double.transfer local 4096
"$py" -B -m synthesis.relativity.double.transfer local 32768
python3 -S -m synthesis.relativity.double.intervals
~~~

[Source PDF URLs and digests](sources.json) · [Local result digests](local.json) · [Shared scheduler handoff](handoff.md)
