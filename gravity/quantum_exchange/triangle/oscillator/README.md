# Can one exchange law serve a cavity and its controller?

Square-root occupation scaling gives both the photon-dependent cavity timings and an effectively constant controller amplitude in the stated limit. The reduction has a finite-time error bound that includes redistribution of energy as the circuit runs. It requires a supply concentrated in occupation relative to its mean. The original broad triangular supply retains a measurable-law difference even as its size increases. A separate single-link experiment strongly disfavors that broad square-root preparation as a common description of these controls. The data do not identify the occupation distribution of the hardware. [Cavity measurements, supplementary Fig. S2](https://web.physics.ucsb.edu/~martinisgroup/papers/Hofheinz2009supp.pdf) · [Loop and single-link measurements, Figs. 2, S2 and S3](https://arxiv.org/pdf/1606.00077v3)

## One physical assumption, two device calibrations

The existing cavity derivation adds the amplitudes for removing any one of m identical excitations in a symmetric mode and saturates the emitter after one absorption. The normalized sum gives a matrix element proportional to √m. Apply that same law to **both** modulated links of the three-site ring. For each supply write b|m⟩ = √m |m−1⟩. Replace the old unit lowering shift S by b/√N, where N is the chosen mean occupation. The one-quantum link hopping is then j/√N in angular-frequency units. The nominal effective hopping j = 2π × 2 MHz is the published resonant half-amplitude. The static 1–2 link keeps its calibrated hopping j. Both real displacement terms, including the counter-rotating partners, are retained. The source of the laboratory clock and the 35 MHz detuning are unchanged. [Existing symmetric-excitation derivation](../../../../simulator/README.md#what-fixes-the-photon-number-dependence) · [Original terminal moves](../full_controller/README.md)

This normalization matches the amplitude for lowering from level N and the mean squared absorption matrix element for any supply with mean N. It fixes the classical carrier exactly for a coherent state. Its mean field can differ for a triangular state. The circulation rate alone fixes a product of the one-quantum coupling and √N. It does not independently measure either factor. The authors describe a flux-modulated inductive coupler. Representing each flux supply by a single harmonic mode with equally spaced levels is an additional physical assumption. The cavity and the loop each retain their own apparatus calibration. [Coupler architecture and flux measurements, Fig. S1](https://arxiv.org/html/1606.00077)

We kept the links open as in the earlier waveform baseline and chose the following preparations before scoring the comparisons.

| Supply state | Mean per supply N | Standard deviation per supply | Comparison |
| --- | ---: | ---: | --- |
| Original triangular shape | 24 | 7.586 | Width w = 24, broad relative to the mean |
| Same shape moved up the ladder | 576 | 7.586 | N = w², same amplitudes and phase precision |
| Coherent oscillator | 576 | 24 | Poisson occupation distribution and the nominal drive phase |

For either triangle, the packet amplitudes are proportional to w−|m−N| on the interior of their support. We run the product locked to the trigger and the entangled packet with fixed total 2N separately. For the fixed total the standard three-site reference averages the common phase. For the product and coherent states it uses the published nominal phase convention. We also replay the w = N = 128 fixed packet used for the original six contrasts. Neither a controller width nor a common phase was fitted. [Preparation and trigger assumptions](../trigger/README.md)

## Error over an entire run

Let Uₛ denote the original flat-shift evolution and Uᵦ the square-root evolution on the same ladders. Let Dᵢ = mᵢ−N be the displacement from the supplied mean in arm i, with initial root-mean-square displacement σᵢ. The following estimate applies to both correlated and product states. It also holds for a finite common ladder with hard ends.

1. Under the flat evolution, only one link changes the count on arm i. The norm of [Dᵢ,Hₛ]/ℏ is at most 2j. Hence ‖Dᵢ Uₛ(s)ψ‖ ≤ σᵢ+2js for every s. This is the allowance for spreading and drift.
2. For a lowering move, |√(m/N)−1| ≤ |m−N|/N. A raising move uses m+1 and costs at most one additional unit in this estimate. Summing the two links and integrating their generator difference along the flat evolution by Duhamel's identity gives

       ‖(Uᵦ(t)−Uₛ(t))ψ‖ ≤ B(t)
       B(t) = [jt(2σₐ+2σᵦ+2) + 4(jt)²] / N .

3. A site observable of norm one, including the signed destination contrast, changes by at most min(2, 2B). For a site probability alone, min(1, B) suffices by the trace-distance bound. A gate projection shared by both links and common dynamics of an additional trigger leave the commutator estimates valid, provided the trigger itself does not change the supply counts.

The triangular variance is exactly (w⁴−1)/[5(2w²+1)], from summing the squared integer amplitudes. At fixed w and observation time, the bound goes to zero as N grows. For example, w = 24 and N = 524,288 guarantee an absolute contrast difference below 0.00690 throughout 1,400 ns. This is a sufficient numerical example, well above the means used for the empirical comparison. The same worst-case bound is uninformative at N = 576 over that full interval. The small differences reported below at 576 come from solving the actual states. [Rational bounds](bounds.py)

There is a distinct bound for the coherent drive. In the interaction picture displace each oscillator by its initial coherent amplitude. The vacuum block now generates exactly the independent three-site cosine reference. The coupling out of that block has norm at most λ = √2 j/√N because a fluctuation photon in A and one in B occupy orthogonal states. The amplitude in its complement is at most λt. Feeding that amplitude back into the vacuum block changes the vacuum component by at most λ²t²/2. A site measurement has no matrix element between the two blocks. Its norm-one expectation therefore differs from the classical prediction by at most min(2, 2λ²t²) = min(2, 4(jt)²/N). For N = 131,072 the bound is below 0.00946 through 1,400 ns. This calculation includes quantum backreaction on the supplies.

## Why increasing the original packet size fails

In the original family w = N, the fractional standard deviation approaches 1/√10. One can exhibit an actual difference between the predicted observables. In the **resonant** fixed-total ring the flux-odd cubic term of P₃−P₂ at Φ = +π/2 is 2(jt)³ times the overlap of the two interfering transfer paths. The flat law gives 1−3/(2w²+1) for that overlap. With vₖ = max(w−|k|,0) and Z = Σvₖ², the square-root law gives

    Σₖ vₖvₖ₋₁ √[(N+k)(N−k+1)] / (NZ).

At w = N = 128 the two overlaps are approximately 0.99991 and 0.94934. Taking the Riemann sum for w = N → ∞ gives 3∫₀¹(1−x)²√(1−x²)dx = 15π/16−2 ≈ 0.94524 for the square-root law. The flat overlap tends to one. Fixed fractional width therefore leaves a finite difference in the resonant circulation coefficient. All empirical waveforms below use the full two-way interaction.

There is a consequence for the earlier trigger result as well. In the full square-root circuit the initial P₃/P₂ ratio is ⟨(b+b†)²⟩/N with the link phase included in the state. For the fixed-total packet it is 2+1/N. For a coherent supply of phase β it is 4cos²β+1/N. The earlier balanced *unit-shift* interferometer gives 2 for the fixed packet. Its exact calibration belongs to that interaction. The small additional term exemplifies a prediction one would lose by treating the two models as identical at finite occupation. [Trigger calibration](../trigger/README.md#a-phase-measurement-that-predicts-the-onset)

## Replay of the existing measurements

The Hofheinz one-photon optimum of 24.0528 ns fixes the cavity time scale once. The existing simulator then predicts all 14 higher optima with t₁/√m, with RMS error 0.2861 ns. The flat timing alternative has RMS error 15.1149 ns. Each higher occupation favors the square-root law over both the constant-duration and inverse-occupation controls. The pulse settings share preparation stages and lack individual quoted errors. [Signed cavity residuals](results/cavity.csv) · [Published pulse protocol](https://web.physics.ucsb.edu/~martinisgroup/papers/Hofheinz2009supp.pdf)

In the loop, all the models below predict all four measured nonzero-flux directions. The first numerical column is RMS contrast error on Fig. 2c at 100 and 200 ns, pooling all three fluxes. The other columns are RMS population errors on the 364 early and 1,342 later visible Fig. S3 site–column marks, using the original time axis, masks and calibration. The two figures use the same experimental programme. No switching delay or readout correction has been added.

| Supply and link law | Six contrasts | Populations to 300 ns | Populations after 300 through 1,400 ns |
| --- | ---: | ---: | ---: |
| Broad fixed total, flat | 0.13036 | 0.06589 | 0.24365 |
| Broad fixed total, square root | 0.09136 | 0.05569 | 0.22563 |
| Broad locked, flat | 0.11804 | 0.06593 | 0.24168 |
| Broad locked, square root | 0.06912 | 0.05871 | 0.24122 |
| Narrow fixed total, flat | 0.13037 | 0.06590 | 0.24393 |
| Narrow fixed total, square root | 0.12967 | 0.06560 | 0.24261 |
| Narrow locked, flat | 0.11805 | 0.06594 | 0.24193 |
| Narrow locked, square root | 0.11737 | 0.06563 | 0.24031 |
| Coherent, square root | 0.12543 | 0.06667 | 0.25263 |
| Prescribed cosine, locked | 0.12808 | 0.06764 | 0.27136 |

Nearly equal errors against the data can hide different predictions. Across the later locked marks the two broad laws differ by 0.188 RMS from **each other**, with a maximum discrepancy of 0.444. The narrower laws differ by 0.00324 RMS and at most 0.01049. For the broad fixed-total preparation the later raw mean squared error improves even when every observed ordinate varies across its vertical graphical range. That sign is unresolved for the broad locked preparation. For the coherent case both the finite pump and the prescribed drive still accumulate timing error over the long trace. The previous w = N = 128 fixed-packet full contrast RMS was 0.13504 under the flat law. The new square-root replay yields 0.10474. An improving six-point score alone cannot identify the controller. [Contrasts and signed differences](results/contrasts.csv) · [Population and ripple scores](results/waveforms.csv) · [Direct model differences and graphical sensitivity](results/root_vs_flat.csv)

Applying the single-link span diagnostic described below to the ring itself makes the loss of oscillation visible without borrowing a preparation across experiments. On the 172 available Q3 marks from 980 through 1,400 ns the observed span is 0.657 (graphical range 0.597–0.723). The broad locked square-root packet gives 0.042, and the broad fixed-total square-root packet gives 0.518. The narrower packets give 0.501 locked and 0.616 fixed total. The coherent oscillator gives 0.734. These retrospective shape checks reuse the same marks as the RMS scores. Several candidate states still miss the observed span. [All sites and matched samples](results/loop_spans.csv)

![Published occupation of site 3 and the two controller laws for broad, narrow and coherent preparations.](results/waveforms.png)

## A separate run with just one modulated link

Roushan et al. also initialized the higher-frequency qubit Q1 and measured its population with a single link. Fig. S2a scans qubit detuning for static hopping of nominally 2 MHz. Fig. S2b keeps the qubits 35 MHz apart and scans the modulation frequency at nominally 4 MHz drive amplitude. We used the nominal centers, zero detuning and 35 MHz respectively. This tests transferring the proposed supply preparation to a separate run and link. The square-root model predicts dephasing because different occupations swap at different rates. In the rotating-wave reduction the high-site survival is Σₘ pₘ cos²[jt√((m+1)/N)]. Emission into the supply introduces the +1. The numerical comparisons retain the fast terms. For fixed-total loop preparation the single arm has a number-diagonal marginal. For the locked and coherent preparations we retain their coherence. [Supplementary figure and protocol](https://arxiv.org/html/1606.00077) · [Extracted central lines](figure_s2.csv)

The score for persistence is the 90th minus the 10th percentile of Q1 population in each window. It tests whether large oscillations survive despite a drift in their timing. We also retain all pointwise residuals. Each window contains 111 image rows. The open-loop coupling, controller means, widths and preparations are the ones used above.

| Population span | 20–480 ns | 980–1,440 ns |
| --- | ---: | ---: |
| Measured modulated link | 0.887 | 0.852 |
| Measured static control | 0.877 | 0.877 |
| Broad square-root, untagged marginal | 0.642 | 0.028 |
| Broad square-root, locked | 0.635 | 0.043 |
| Narrow square-root, locked | 0.905 | 0.934 |
| Coherent square-root | 0.897 | 0.778 |
| Nominal prescribed cosine | 0.906 | 0.953 |

The late graphical span range of the modulated record is 0.798–0.901. The narrow triangle overshoots and the coherent state undershoots that interval. The broad packet loses almost the entire oscillation. At nominal rate its late raw RMS error can appear smaller than that of the classical drive (0.339 versus 0.651) because the classical prediction is far out of phase while the broad prediction sits near one half. The static control has a nominal late RMS error of 0.695 despite retaining the observed span. A pointwise score and a check of oscillation contrast answer different questions.

For a timing sensitivity check we fitted **only panel a** with offset + visibility × cos²(jₐ t). All 344 static rows give jₐ/(2π) = 1.78133 MHz, offset −0.00875 and visibility 0.96877. Keeping these values fixed for panel b gives a late span of 0.035–0.042 for the broad square-root preparations, 0.907–0.908 for the narrower ones and 0.776 for the coherent oscillator. Late raw RMS errors for the locked cases are 0.326, 0.160 and 0.149 respectively. The driven standard yields 0.155. This assumes transfer of both the effective static rate and the readout calibration between panels. It does not recalibrate the three-qubit run. The broad-packet discrepancy survives either timing convention. [All spans and RMS errors](results/single_link.csv) · [Static-control calibration](results/static_calibration.csv)

![Single-link measurements and square-root predictions with timing and visibility transferred from the separate static control.](results/single_link.png)

The single-link comparison supports using relative occupation spread as a condition on a controller model. Interpreting it as a measurement of a unique mean photon count would additionally require an independently defined controller mode, its single-quantum coupling or calibrated photon statistics, and the readout and pulse transfer functions. A distributed flux line and a single oscillator are physically different descriptions. The common square-root law is a viable simplification with an explicit regime of validity. A five-dimensional derivation of the symmetric-mode coupling or of the actual flux-line state remains open.

## Numerical and graphical checks

The oscillator calculation uses the interaction picture of the bare site and supply energies. Resonant hops are static. Creating a supply quantum while raising the site acquires exp(2iωt). On each supply the lowering edge from m to m−1 has strength j√(m/N) and the reverse edge is its adjoint. The integrator evaluates site occupations directly at the archived times with DOP853. For a coherent pump it evolves the displaced fluctuations, initially in vacuum. Independent checks compare with a direct number-basis coherent evolution, the original flat circuit, and small dense Schrödinger-picture propagators. Tightening the integration tolerances tenfold in the broad locked square-root run changed the population at the 1,706 measured marks by at most 1.36 × 10⁻⁸. The hard walls of the earlier 0…48 controller are replayed separately in the rows ending in `-box`. All main comparisons allow spreading past the initial packet. [Evolution code](evolution.py) · [Numerical checks](test_evolution.py)

There is a separate bound for deleting remote numerical levels. To reach the first omitted upper level at distance L from the top occupied level h = N+w−1, a state crosses L distinct number cuts. At the kth cut the only crossing operator has norm j√((h+k)/N). On either side the projected evolution is unitary. Integrating the incoming amplitude successively and then the last omitted-edge residual bounds the state error for one face by (jt)ᴸ/L! times the product of these L square roots. This also bounds a lower face. Sum over at most four faces, with no lower-face error at physical vacuum. The ratio of successive positive terms tends to zero. Integer and fractional arithmetic find L such that the state error is at most 10⁻⁸. The 1,400 ns square-root runs use L = 113 at N = 24 and L = 65 at N = 576. The two-oscillator displaced run omits total fluctuation occupations from L = 19 at N = 576. Its analogous one-face bound is (√2 jt/√N)ᴸ/√(L!), since the norm of the summed raising links into sector k is at most j√(2k/N). These bounds govern ladder truncation. Numerical integration and digitization have their own errors. [Finite cutoff calculation](bounds.py)

Fig. S3 uses the previously archived bright marks. Fig. S2 uses the native raster on PDF page 10, with time (594−row) × 1500/361 ns and center columns 248 and 579. We took the median decoded probability over the central five columns, mapping RGB values to the nearest median RGB from each vertical row of the figure’s own color bar. The graphical intervals use all five columns and the neighboring time rows, with one color-bar row of extra allowance. The interval for the percentile span follows from monotonicity of quantiles in their inputs. Colors in adjacent rows are correlated, and no shot covariance or statistical confidence level is available. The 344 rows per panel omit the axes and the text overlay. [Extractor and pixel checksum](extract_link.py) · [Experimental manuscript](https://arxiv.org/pdf/1606.00077v3)

## Reproduction

Run from the project root. The analytic bounds and original simulator require only Python's standard library. The new waveform studies use NumPy, SciPy and Matplotlib. Optional re-extraction uses Poppler and Pillow.

```sh
python3 -S -m gravity.quantum_exchange.triangle.oscillator.bounds
OPENBLAS_NUM_THREADS=1 python3 -m gravity.quantum_exchange.triangle.oscillator.study --jobs 3
OPENBLAS_NUM_THREADS=1 python3 -m gravity.quantum_exchange.triangle.oscillator.single_link
python3 -m gravity.quantum_exchange.triangle.oscillator.plot build/triangle-oscillator
python3 -m unittest gravity.quantum_exchange.triangle.oscillator.test_evolution
python3 -S -m unittest discover -s simulator -t .
python3 -S -m simulator check --json
python3 -S -m simulator check --preparation stage-survival --json
```

The report writes all individual signed waveform residuals as CSV in `build/triangle-oscillator`. The bundled copies are compressed losslessly. The 13 original simulator cases reproduce their previous signed residuals under both simulator preparations, with eight passing cases and five open measurement gaps. [Loop residuals](results/waveform_residuals.csv.gz) · [Single-link residuals](results/single_link_residuals.csv.gz)

To repeat the new image reduction, use the same arXiv v3 source PDF as the [parent study](../full_controller/README.md#numerical-checks-and-reproduction).

```sh
pdfimages -f 10 -l 10 -png build/triangle-exchange/roushan.pdf build/triangle-oscillator/chevron
python3 -m gravity.quantum_exchange.triangle.oscillator.extract_link build/triangle-oscillator/chevron-000.png > build/triangle-oscillator/figure_s2.csv
```
