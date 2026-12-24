# Which 54.4 eV hydrogen measurement should set the absolute scale?

**Decision on 14 December 2026.** Use the closed interval **1.91699984–3.03000000 a₀²** (rounded here) for the angle-integrated, direct 1s → 2p excitation cross section at 54.4 eV. Retain the two original comparisons at their own widths. Mark the open region between 2.34299980 and 2.55 as supported by neither original interval. A number there passes only the merged criterion. The measurements do not identify which calibration is in error. A model can still fail outside both limits, and a shared experimental bias could put the true value outside the merged interval.

The endpoint rule is the smallest single closed interval containing both reported bands. The widths have different meanings. There is no new central value, confidence level or likelihood. Neither an average nor the fraction of simulations that pass estimates the true cross section. [Executable decision and signed residuals](adjudication.py) · [Unmodified source limits](scale.py)

## What was measured

| Evidence | Absolute scale in a₀² | What limits the comparison |
|---|---:|---|
| Williams (1981) | 2.79 ± 0.24, hence 2.55–3.03 | The project uses the printed two-error width. The paper describes a separate photon count corrected for other light and converted to the total using the angular response. |
| James et al. (1997) | 0.678π = 2.1300, hence 1.9170–2.3430 | The fitted optical excitation curve has an estimated 10% absolute uncertainty. Its statistical precision alone cannot set this interval. |
| Long, Cox and Smith (1968), two later reductions | 0.708π = 2.2242 or 0.789π = 2.4787 | One relative scan, two normalizations. One reduction falls within James and the other in the gap. |

[Williams, pp. 1202 and 1211, §4.2](https://doi.org/10.1088/0022-3700/14/7/014) distinguishes photon singles, scattered electrons and coincidences. The MgF₂ window also admitted nearby molecular radiation. The authors checked the Lyman α fraction with an oxygen filter and used beam chopping and dissociation information. They raise the possibility of an absolute scale error, without a measured correction to the separate integral. The [2006 corrigendum](https://doi.org/10.1088/0953-4075/39/20/C01) addresses angular correlations. It supplies no replacement total. Reconstructing the total from differential channels using that total in their reduction would reuse a calibration.

[James et al., Tables II–III and discussion](https://ntrs.nasa.gov/api/citations/19980111017/downloads/19980111017.pdf#page=12) correct for molecular emission, polarization and cascades. Their scale uses a high-energy extrapolation anchored to oscillator strength. Their 10% allowance reflects sensitivity to the extrapolation. Raising the preferred value by the published alternative normalization of about 4.8% with the same relative allowance still leaves about 0.095 a₀² to the Williams lower limit. The uncertainty cannot be resolved by selecting the reference curve closest to one measurement. [Tabulated input](data/james1997.csv) · [Calibration and shape checks](README.md#two-absolute-measurements-constrain-the-same-strength)

## Independent checks

[Long, Cox and Smith, Table 2 and §5](https://nvlpubs.nist.gov/nistpubs/jres/72A/jresv72An5p521_A1b.pdf) report optical intensities bracketing the energy at 48.6 and 68.6 eV. The observations include cascades and use a Born normalization at 200 eV. The small counting errors are insufficient to establish the absolute direct cross section. [James et al., p. 1070](https://ntrs.nasa.gov/api/citations/19980111017/downloads/19980111017.pdf#page=2) compare two interpolated reductions. Van Wyngaarden and Walters use a theoretical 200 eV scale after polarization and cascade corrections. Heddle and Gallagher use a Bethe–Fano extrapolation and regard their result as an upper estimate. The reductions differ by 11.44%. The scan favors a lower scale, but extrapolation and cascade assumptions prevent a decisive independent selection. Renormalizing it to James cannot independently validate James.

The [1998 experimental review](https://www.publish.csiro.au/ph/pdf/p98023#page=9) discusses large-angle uncertainty. [Grafe, Sweeney and Shyn](https://doi.org/10.1103/PhysRevA.63.052715) study the unresolved n = 2 excitation at lower energies. The [later third-shell measurements](https://doi.org/10.1088/0953-4075/39/3/023) use another final state and a calibration linked to the earlier n = 2 measurements. None supplies the missing independent absolute 54.4 eV direct integral. The [angular reconstruction](../pair_contact/README.md) provides a useful internal check but shares Williams data.

Reopen the decision if an independent absolute determination with documented incident-energy profile, optical efficiency, angular acceptance, molecular background and cascade correction becomes available, or if archived detector calibrations establish a signed error large enough to separate the alternatives. Disagreement alone does not demonstrate which instrument failed.

## How to use the result

The working parity register flags two comparisons as **merged**. The material calculation gives 2.35106 in the gap, and the singlet pair gives 2.30859 in the James band. The Williams reference is 2.85260. Both candidate predictions still fail the original Williams test. The original James reference and the singlet replay retain their independent roles. The simulator checks the original protocol digests before applying the decision. An original pass that regresses remains a regression. The original signed scores remain in the measurement suite. No angle, polarization, relative yield, other energy, molecular correction, or third-shell interval is widened.

The [new calculation](../../../../../repo/continuity/interval-research.md) substitutes just row 105 in the 64 priority readings. Old mixtures retain their training inputs, including the original total. The subsequent impossibility test allows **more** freedom by allowing all nonnegative combinations of the stored components. Its final certificate omits row 105 entirely.

~~~sh
python3 -S -m quantum.electron_current.collision_light.response.prompt_light.adjudication
python3 -S -m unittest simulator.test_absolute_scale simulator.test_parity
python3 -S -m simulator parity --preparation ideal --json
python3 -S -m simulator parity --preparation stage-survival --json
~~~
