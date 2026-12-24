# Which public measurements test one history through different instruments?

**17 December 2026.** The most direct next binary test is **PSR J1537+1155 (B1534+12)**. Its measured change of orbital period can be tested using a distance from sky positions. For a test of the clock law without stellar modelling, use the nearly vertical Tokyo clocks alongside the long optical link between Braunschweig and Garching. For a test of the observation procedure itself, use PSR J1906+0746. Its inferred masses change when the timing fit allows the projected orbit to drift.

Start with [Hajduch’s local proposal](../../../foundations/five_dimensional_model/five_dimensional_process_model.md) and retain the [existing pulsar controls](../action/distance-windows.md). A material state contains the bodies, their motion, spin and local clock phases. Signals propagate between emission and reception events. The observable is a pulse arrival, a polarisation angle, an apparent sky position or a frequency ratio. Fix the physical parameters once per system. A second instrument can have different calibrated sensitivities, offsets and noise. Changes to the common dynamics or the response of ideal clocks must apply across systems.

[First results, decisions and active studies](transfer.md) · [Source files and credit](data/README.md) · [Node checks](verify.py) · [Earlier Double Pulsar controls](../double/evidence.md)

## 1. Measure the distance separately from the change in period

[Ding et al., Tables 1–3](https://arxiv.org/pdf/2110.10590#page=4) give 13 sky positions measured by very long baseline interferometry (VLBI). Their [released astrometry](https://raw.githubusercontent.com/dingswin/publication_related_materials/9c3549b3b74cd8e0eed62976b88d81baa812b86e/J1537%2B1155/J1537%2B1155.pmpar.in) includes the systematic errors. The companion file has random errors alone. The authors recommend the VLBI bootstrap for a timing-independent analysis. It gives parallax **1.07 (+0.09/−0.08) mas** and distance **0.93 ± 0.07 kpc**. The direct fit gives 1.06 ± 0.07 mas. These are reductions of the same positions. Their Bayesian result uses timing priors. Keep it as a sensitivity check. The often quoted 1.051 ± 0.005 kpc is inferred assuming GR and the measured decay. Using it to test the decay would be circular.

Take the phenomenological DD column of [Fonseca, Stairs and Thorsett, Table 3](https://arxiv.org/pdf/1402.4836#page=7). Parentheses on published inputs indicate uncertainty in the last digits.

| Use | Observable | Reading |
| --- | --- | --- |
| Common orbit | Period, eccentricity, projected semimajor axis | 0.420737298879(2) d, 0.27367752(7), 3.7294636(6) light-seconds |
| Mass constraints | Periastron advance and periodic Einstein delay | 1.7557950(19) °/yr and 2.0708(5) ms |
| Reserve for prediction | Shapiro shape and range | 0.9772(16) and 6.6(2) µs |
| Reserve for prediction | Apparent period derivative | −136.6 ± 0.3 fs/s |
| Separate profile analysis | Spin precession | 0.59 (+0.12/−0.08) °/yr |

Use the [moving-pair advances](../action/derivation.md) and the GR advance with the same two mass constraints. Solve separately under each law. Compare directly to the **apparent** derivative. Add the projected Galactic acceleration and the transverse-motion term to the predicted intrinsic derivative,

$$\dot P_b^{\rm obs}=\dot P_b^{\rm int}+P_b[(\mathbf a_{\rm source}-\mathbf a_{\rm observer})\cdot\hat{\mathbf n}+\mu^2 d]/c.$$

Draw distance and proper motion together from the astrometric fit. Recompute the acceleration at each distance and keep each Galactic model separate. The line inferred by subtracting a GR prediction from the measurement is a diagnostic only. **Correction.** [Ding et al., MSPSRπ §8.3](https://arxiv.org/pdf/2212.06351#page=18) found a coding error in the original Galactic correction. The revised value is −5.1 ± 0.4 fs/s, giving an intrinsic-to-GR ratio of 0.96 ± 0.02. Retain the original −1.9 ± 0.2 and 0.977 ± 0.020 only to reproduce the history. The [independent calculation](transfer.md) starts from the positions and the apparent derivative.

The Shapiro parameters share the timing fit. [The profile analysis](https://arxiv.org/pdf/1402.4836#page=4) also uses orbital elements. Preserve its Mark IV subset, 0.48 (+0.09/−0.07) °/yr, and the full result without adding their significances. Assess correlated fits using componentwise residuals until a joint likelihood is available. If a candidate misses only decay, inspect distance and Galactic acceleration first. If it misses the pulse delays at a common inclination, the distance correction cannot repair that.

## 2. Change how much motion offsets gravity

Use geocentric nonrotating coordinates and the speeds of the two Earth-fixed laboratories. In the sign convention of [Nosske et al., equations 2–4](https://arxiv.org/pdf/2611.27588#page=4), write the leading fractional shift as

$$y=A\,\Delta U/c^2+B\,\Delta Z/c^2,\qquad \Delta W=\Delta U+\Delta Z.$$

Here U denotes the gravitational part, Z the centrifugal part and W their total. The baseline has A = B = 1. Test the coefficients predicted by the physical clock law. Free coefficients are a diagnostic for a missing contribution. Compare frequency ratios on the optical link after a co-located calibration. Both contributions affect elapsed proper time. Instrument transfer includes link noise, synchronization, systematic clock offsets and the actual averaging operations. A decomposition inferred by this procedure depends on the specified coordinates and calibration.

* **Vertical.** In [Takamoto et al.](https://doi.org/10.1038/s41566-020-0619-8), two strontium clocks at Tokyo Skytree were compared across about 450 m. [The authors' account, Figure 5](https://www.oit.ac.jp/labs/is/system/shinkai/Papers/2502_OpticalLatticeClockGR.pdf#page=14) gives 11 readings, a campaign laser and local-gravity prediction of (49,337.1 ± 1.4) × 10⁻¹⁸ and a fractional violation estimate of (1.4 ± 9.1) × 10⁻⁵. Preserve the same-height return check. The October-only height and campaign mean differ. The laser and gravimeter already measure effective gravity. Separate rotation explicitly before varying B. The vertical contribution from rotation is small relative to the total but relevant at this precision.
* **Same laboratories, two clock pairs.** [Grotti et al.](https://arxiv.org/pdf/2309.14953#page=4) measured 3918.1 ± 2.6 m²/s² against 3915.88 ± 0.30 m²/s² from geodesy, using two strontium clocks. Their [PTB release](https://doi.org/10.7795/720.20250315) contains five daily results in each of two local campaigns and the intervening remote campaign. For this paper the reported geopotential includes rotation. Do not add a second rotational correction. Carry the shared non-lattice systematic terms across all days, the lattice terms within campaigns, and the local height errors once per campaign. The daily averages and time series are the same observations.
* **Large cancellation.** The [November 2026 preprint](https://arxiv.org/pdf/2611.27588#page=5) compares transported strontium at MPQ to an ytterbium ion at PTB using their co-located ratio. In units of 10⁻¹⁹, the geodetic total is **436,607 ± 35** and the measured shift is **436,661 ± 47**. The gravitational and rotational terms are +1,271,061 ± 38 and −834,454 ± 15. The first is derived from W minus Z. Propagate uncertainty in W and Z, preserving any covariance. The reported gravitational violation parameter (4.3 ± 4.6) × 10⁻⁵ uses a separate Lorentz-invariance constraint. The data statement still contains a placeholder DOI. We have the published summary in the preprint and the earlier daily release, with different clocks and site ties.

**Check the ratio direction before comparing signs.** The [co-located calibration, Table I](https://arxiv.org/pdf/2608.01916#page=3) gives Yb⁺/Sr = 1.4959916185449005881(65) over C0–C3. The [redshift paper's methods](https://arxiv.org/pdf/2611.27588#page=9) use Sr/Yb⁺. If both raw ratios are given as Yb⁺/Sr, compute the local ratio divided by the remote ratio, minus one. The local calibration already entered the quoted redshift. Do not apply it twice. The remote campaign took place in 2024. C0–C3 span both sides of that campaign. A genuinely earlier-only test must freeze the calibration available before transport.

The Tokyo and German comparisons have different ratios of gravitational to rotational shift. This makes them useful together. The two German campaigns test transfer across different clocks on a similar baseline. They share aspects of geodesy. Keep their actual endpoint heights, tides and calibrations separate. Predict the remote readings from local measurements and geodesy before considering an offset fit. A match would test the common law for the total tick rate. It cannot establish a unique division into physical evolution and observation.

## 3. Can the pulse geometry constrain an apparent orbital drift?

[Vleeschower et al., Table 2](https://arxiv.org/pdf/2602.05947#page=5) report two reductions of the same 18-year campaign on J1906+0746. The DD fit gives an Einstein delay of 459 ± 2 µs and an apparent period derivative of −565 ± 2 fs/s. Under DDGR, holding the projected axis constant gives a pulsar and companion of 1.316(5) and 1.297(5) solar masses with inclination 44.8(2)°. Allowing its derivative to vary gives 1.42(3) and 1.19(3) solar masses, inclination 50(1)° and a drift of −1.8(6) × 10⁻¹³ light-seconds per second. The drift is correlated with the clock delay. These masses are conditional inferences from a GR timing model.

**Preserve the disagreement.** The [preprint discussion](https://arxiv.org/pdf/2602.05947#page=11) also quotes ±0.05 solar masses, and its aberration estimate uses 50(2)°. Keep the table and the wider uncertainties. Use the inclusive widths for unresolved uncertainty. The isolated 10⁻³ in the conclusion conflicts with the abstract, table and sections 3 and 4, which support 10⁻¹³. Keep the two physical fits paired with their own geometry. There is no independent basis here for excluding either branch.

[Desvignes et al., Table S1](https://arxiv.org/pdf/1909.06212#page=35) fit polarisation with inclination and spin precession free, obtaining 45 ± 3° and 2.17 ± 0.11 °/yr. Both timing inclinations are within two of the reported polarimetric errors. These two profile constraints share nuisance parameters. Refit the main pulse and interpulse jointly, using early epochs to predict later position angles. Compare with the timing solution afterwards. Preserve timing noise, the glitch around MJD 56664, proper motion, aberration and potential torques from the companion. A measured change in projection alone cannot identify the companion.

The [calibrated profile archive](https://zenodo.org/records/3354349) is in `build/public-clock-data/1906_calibrated_pulse_profiles_archives.zip`. Its MD5 matches the deposit, `3cef72c5f402ed51c61bd9e1c7d338ad`. **Apply the archive's 90° position-angle correction only to Nançay BON data before MJD 54500** before fitting the rotating vector model. Preserve the original angles. The [2026 release statement](https://arxiv.org/pdf/2602.05947#page=13) lists FAST project PT2021_0001 and the MeerTime portal. The exact timing arrivals, ephemerides and noise models are available by author request. We did not obtain those files or contact the authors. The profile archive enables an observation-model test on its own.

## 4. What is known independently about J1757−1854?

[Singha et al., Table 2 and Figure 8](https://arxiv.org/pdf/2606.23926#page=10) give a dispersion measure of 378.194(1) pc cm⁻³ and poorly constrained distances inferred from it. I found no direct J1757−1854 parallax in the [PSRπ release](https://safe.nrao.edu/vlba/psrpi/release.html) or the [Cornell compilation](https://hosting.astro.cornell.edu/research/parallax/). This search cannot rule out an unindexed observation. Treat the [near and far windows](../action/distance-windows.md) as conditional, retaining all three original markers and their inclusive systematic envelope.

The [NE2025 data](https://github.com/stella-ocker/mwprop/tree/b16e7ea62a97fe263441e80fe6cd08ca2e4e12e0/ne2025f/cal.NE2025) contain 45 clusters and 126 pulsar parallax distances plus a distinct scattering catalogue. These data help assess how far the electron-density model is being extrapolated. They helped construct it. Testing NE2025 on those same inputs cannot supply an independent uncertainty. [Ocker and Cordes, sections 2–3](https://arxiv.org/pdf/2602.11838#page=5) discuss the sightline dependence. A neighbouring object samples different plasma. No interpolation between such objects should choose a J1757 distance branch without a validated model for spatial variation.

## Reproduction and limits

The [node recipe](../../../rip_queue/recipes/observations-public-check.json) completed under ID `8b1cffcf9d7d4dde991356fd00a45bdd` on private revision `af9a5e3775d5950243db0c542f19d0ad8037a1c4`. The [follow-up](transfer.md) checks the direct errors, resamples the paired positions and compares geodesy with clocks. Keep calculations and any extensions on the compute nodes.

~~~sh
python3 -S -m rip_queue.client studies
python3 -S -m rip_queue.client status 8b1cffcf9d7d4dde991356fd00a45bdd
python3 -S -m rip_queue.client fetch 8b1cffcf9d7d4dde991356fd00a45bdd
~~~

Read `checks.json` in the evidence. The stellar position fit uses a fixed tangent plane, decimal years, the built-in Astropy Earth ephemeris and diagonal coordinate errors. It reports leave-one-epoch results. It does not reconstruct the VLBI calibration or bootstrap. Compare the direct parallax, two proper motions and reduced chi-squared with Ding's Table 2 before using it. The daily PTB reduction uses rounded table values, inverse daily variance weights, the published approximate Birge scale of 1.7 for Local 1, an empirical scale and an unscaled control. Check the published local offset of (50 ± 32) × 10⁻¹⁸ and the geopotential result before interpreting differences. Keep the pre-transport and post-transport estimates separate. These checks audit measurement inputs. They do not score a new physical law.
