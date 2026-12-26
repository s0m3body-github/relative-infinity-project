# What the 261 comparisons tell us

[Five questions about Hajduch’s thesis](questions.md) · [Scope and contributions](contributions.md) · [Outside review and future predictions](prediction.md) · [Clock study](../../../gravity/orbits/clock_case/README.md)

**A comparison is a decision about a specific rule on a specific record.** Several rules can use the same record. Some share a prediction with their reference by construction. The [14 December table](../../../simulator/measurement-results.md) is a history of tests. Combining its passes into a success rate for one theory would answer the wrong question.

[Audit the register](../../../simulator/register-audit.md) for record sizes, use of shared data, two nominal passes with higher RMS error and the conditions for a held-out test. The [Particle Love replay](../../../quantum/particle_love/methods.md#the-paired-replay) compares both archived samplers with 40 million fresh pairs.

## Reproduce the review

From the public repository root with Python 3.12 and NumPy, run either command.

~~~sh
python3 repo/publication/evidence/check.py register followups
python3 repo/publication/evidence/check.py
~~~

The first checks every original verdict against the follow-up records for both preparations. The second also recomputes stellar scores, refits ion data and runs a separate simulation. The [code](check.py) reads files directly, checks results against the [saved outputs](expected/) and writes fresh JSON under `build/review/`. This is an internal second calculation. We had access to the first implementation and answers. It does not rerun every physical model or verify every calibration in the register.

## How many passes can distinguish the predictions?

| Result in each preparation | Cases | What to check first |
| --- | ---: | --- |
| Both pass | 132 | Could the instrument resolve the difference? |
| Both miss | 83 | Are the inputs, uncertainty model and conventional calculation adequate? |
| Only the reference passes | 33 | Which assumption first causes the candidate to fail? |
| Only the candidate passes | 13 | How strong is the particular comparator and which data repeat? |

The [CSV](../../../simulator/measurement-results.csv) contains both preparations of the same 261 cases. Of the 132 joint passes, **39 have zero recorded model difference**, 31 have a positive difference below 0.0001%, and 62 lie at or above that threshold. Reading only numbers in the displayed table gives 64 below the threshold. Six entries are printed as strict upper bounds. Checking all six against the CSV gives **70 below the threshold, including the 39 zeros**. [Every case ID, printed bound and count](expected/register.json)

The denominator is the RMS observation. A fraction that small can matter for a precise clock. A larger fraction may be unresolved with a noisy detector. The appropriate comparison uses the difference between the two predictions on the same records, their uncertainties and shared calibration errors. There is no independence count implied by the 62.

## What happened to the 33?

The [ideal](ideal.json) and [stage-survival](stage-survival.json) snapshots record the follow-up decisions and settings. [The join](expected/followups.json) checks case identifiers and verdicts against the CSV in both preparations. Each preparation has 165 reference passes. A link to a successor records which additional rule was tried. The predecessor keeps its failure.

- **27 original cases lead to 22 distinct passing successor cases.** All 22 already appear among the 132 joint passes. Several successors use competing physical assumptions. They cannot be combined into one score.
- **One has incompatible scales.** See the hydrogen decision below.
- **Five whole cases remain open.** They are `desi-acoustic-ruler`, `firas-electron-energy`, `methanol-electron-history`, `ytterbium-drift-electron-oscillator` and `sgra-universal-clock-shadow`. The [new shadow calculation](../../../gravity/orbits/clock_case/README.md) investigates the last failure and preserves it.

The same records retain 32 open components, 12 open calibrations, three unscored alternatives and another merged entry at calibration level. They overlap. Solving five cases would still leave the task of deriving and running a **single** law that retains the joint passes.

<details>
<summary>All 27 original cases and their successors</summary>

| Original reference-only case | Later comparison | Later verdict |
| --- | --- | --- |
| `b1913-calibrated-delay` | `b1913-crossing-delay` | joint pass |
| `helium-ion-extra-width` | `helium-plaquette-lifetime` | joint pass |
| `hydrogen-contact-return-50ev` | `hydrogen-per-encounter-50ev` | joint pass |
| `hydrogen-exchange-ratio` | `hydrogen-seeded-target-ratio` | joint pass |
| `hydrogen-extra-width` | `hydrogen-plaquette-lifetime` | joint pass |
| `hydrogen-impact-ratio` | `hydrogen-seeded-target-ratio` | joint pass |
| `hydrogen-optical-2p-scale` | `hydrogen-pair-optical-scale` | joint pass |
| `hydrogen-resolved-n3-coulomb` | `hydrogen-spectral-contact-n3-angular` | joint pass |
| `hydrogen-resolved-n3-raw` | `hydrogen-spectral-n3-angular` | joint pass |
| `hydrogen-resolved-n3-raw-total` | `hydrogen-spectral-n3-total` | joint pass |
| `hydrogen-resolved-n3-uniform` | `hydrogen-spectral-contact-n3-angular` | joint pass |
| `hydrogen-resolved-n3-uniform-total` | `hydrogen-spectral-contact-n3-total` | joint pass |
| `hydrogen-spectral-uniform-n3-angular` | `hydrogen-spectral-contact-n3-angular` | joint pass |
| `hydrogen-spectral-uniform-n3-total` | `hydrogen-spectral-contact-n3-total` | joint pass |
| `hydrogen-target-ratio` | `hydrogen-seeded-target-ratio` | joint pass |
| `hydrogenic-2s-ion-lifetimes` | `hydrogenic-current-ion-lifetimes` | joint pass |
| `j0337-reciprocal-fall` | `j0337-ratio-exchange` | joint pass |
| `j0348-spectrum-scalar-decay` | `j0348-spectrum-decay` | joint pass |
| `j0651-material-delay` | `j0651-overlap-arrivals` | joint pass |
| `j0651-scalar-eclipse` | `j0651-directional-eclipse` | joint pass |
| `j0651-ztf-frozen-delay` | `j0651-quarter-stellar-clock` | joint pass |
| `j1539-material-surface-gravity` | `j1539-junction-surface-gravity` | joint pass |
| `j1738-scalar-radiation` | `j1738-directional-radiation` | joint pass |
| `j1757-calibrated-delay` | `j1757-crossing-delay` | joint pass |
| `lunar-rigid-rotation` | `lunar-combined-rotation` | joint pass |
| `lunar-scalar-inertia` | `lunar-log-exchange` | joint pass |
| `mercury-linear-clock` | `mercury-range` | joint pass |

</details>

## When the absolute measurements disagree

For `hydrogen-material-p-total` the observable is the direct, angle-integrated excitation of hydrogen from 1s to 2p at 54.4 eV. In units of the squared Bohr radius, [Williams](https://doi.org/10.1088/0022-3700/14/7/014) gives 2.79 ± 0.24 at the printed two-error width. [James et al.](https://ntrs.nasa.gov/api/citations/19980111017/downloads/19980111017.pdf#page=12) give 0.678π with an estimated 10% absolute uncertainty. Their intervals are **[2.55, 3.03]** and **[1.917, 2.343]**. Their calibration uncertainties have different meanings.

Williams reports checks on molecular light, with no measured correction that reconciles the integral. The [corrigendum](https://doi.org/10.1088/0953-4075/39/20/C01) addresses angular correlations. James’s alternative normalization still leaves a gap. A [third scan](https://nvlpubs.nist.gov/nistpubs/jres/72A/jresv72An5p521_A1b.pdf) uses an external normalization and includes cascades. Two reductions of that scan give different answers. It cannot settle the absolute scale independently.

Keep both readings. The smallest enclosing interval is approximately **[1.917, 3.03]**. The calculated 2.35106 lies in the gap between the originals. It passes only the merged bound and receives **no positive support** from either measurement. The enclosure has no assigned likelihood or confidence level. A common systematic could still put the truth outside it.

## Are any of the 13 an advantage over established physics?

We cannot defend that inference. [The case list](expected/register.json) identifies the following dependencies.

| Cases | What the comparison actually tests |
| --- | --- |
| 8 hydrogen | Two rules reuse 33 Williams readings. Two references are scored on the same three photon ratios. Metastable yields reuse photon counts. Several references are historical approximations. |
| 2 molecular spin | One archive and idealized Fourier controls. Detuning, finite pulses, relaxation and readout need matched calibration. |
| 2 J0348 binary | Two hypotheses use the same orbital decay observation. The conclusion depends on the optical stellar calibration. |
| 1 SPT polarization | The listed rival fixes a high expansion rate. Under the alternative WMAP calibration conventional physics also passes, with χ² 44.91 versus 47.68 for the mass trial. |

For the 100 eV hydrogen mixture, the candidate passes the pointwise rule with 9.47% normalized RMS error versus the reference’s 1.73%. At 19.6 eV the pair is 11.47% versus 7.99%. One point outside its own band can fail a rule even when the average error is smaller. We keep the original criterion and both errors.

## Two checks on the highlighted studies

**S2.** [Recomputed distances and ranks](expected/s2.json) use each model’s saved prediction errors. The exponential and harmonic forecasts in the primary panel differ from GR by only 0.0000594 and 0.0000117 respectively in the joint GR covariance distance. The exponential velocity difference peaks near 0.00486 km/s. The equality of the displayed tails is unsurprising. The [clock omission](../../../gravity/orbits/s2_redshift/README.md) instead more than doubles the spectral RMS error. Restoring the flagged position under correlated errors makes all three complete models miss together.

**Particle Love.** A [second implementation](expected/signs.json) used normalized Cartesian Gaussian directions and 4,194,304 pairs in 32 blocks. Reversing the selector changed the simulated record in **28.524%** of pairs with a binomial standard error of **0.022 percentage points**, consistent with the earlier 28.559%. The archived block estimate was 0.025 percentage points. The sign product changed in 13.694%. The paired change requires access to both hypothetical runs. Only one outcome is observed for a trapped-ion pair.

We [refitted all six ion comparisons](expected/ions.json) from 33 plotted readings using a separate least-squares calculation. The preferred shared-choice fraction is 1 in five fits and 0.9875 in the short high-correlation fit. Omitting one point at a time gives 0.9975–1 for the full uncorrelated fit. This is conditional on the specified alternative and contrast model. It establishes no universal lower bound on communication. The shared selection in the [simulation](../../../quantum/particle_love/methods.md) implements a [known protocol](https://arxiv.org/abs/quant-ph/0507120). A physical explanation of that selection at spacelike separation remains open.
