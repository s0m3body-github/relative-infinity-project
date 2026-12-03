# What the graphene heat and light measurements resolve

Lui and colleagues sent equal excitation pulses into graphene on mica. Bringing them from about 275 fs apart to about 100 fs apart increased the measured visible emission by **18.44%**. For the reported pulse profile, a rule that uses only the instantaneous absorbed power gives **0.11%**. This comparison tests whether the visible emission retains a record of the first pulse. Energy can move between electrons and lattice vibrations while the assembly still holds the same total energy. [Published Fig. 3](https://doi.org/10.1103/PhysRevLett.105.127404)

Gu and Zhong measured a different quantity on a graphene coating. Their electrical heater and independent optical measurements give **89.6% ± 4.44 percentage points** of absorbed power appearing as heat in steady illumination. Reconstructing the calibration from the same figure moves the inferred fraction appreciably. Neither experiment records the internal energy of the freely moving sheet and frame at the two clock gates. [Published coating experiment](https://doi.org/10.1038/s41377-023-01167-6) · [The 12.509 ps and 65.323 ps measurements](../heat.md)

## Can an instantaneous rule predict the second pulse?

The monolayer sits on mica. The two orthogonally polarized 30 fs pulses each have a reported absorbed fluence of 0.17 J/m² at a pump photon energy of 1.5 eV. The observable is radiant energy per unit sample area integrated from 1.7 to 3.5 eV. The isolated-pulse data in Fig. 1b give an approximate broadband power exponent of 2.5. We transferred that exponent and the independently characterized pulse width to the changed delay. The experimenters symmetrized the delay trace. We use each positive-delay point once. [Article and supplementary pulse profile](https://arxiv.org/pdf/1006.5769)

| Quantity | Observed | Instantaneous power law | Published electron–optical-phonon model |
| --- | ---: | ---: | ---: |
| Extra emission at 90–110 fs relative to 250–300 fs | **18.442%** | **0.109%** | **20.102%** |
| Prediction minus observation, percentage points | | **−18.333** | **+1.660** |

The means are 0.41834 nJ/m² at 95 and 105 fs and 0.35320 nJ/m² at 255, 265, 275, 285 and 295 fs. Their ratio cancels a common radiometric gain. The 21 visible single-pulse points in Fig. 1b give nominal visible emitted energies of $1.70\times10^{-10}$ to $1.80\times10^{-9}$ of the absorbed energy, over 0.0660–0.3298 J/m². The authors estimate a **factor of ten** uncertainty on the absolute emission scale. The 18.44% refers to a change in this small visible signal. Other wavelengths, transport into the substrate and internal excitations carry separate energy. [Digitized measurements and reference curve](emission-data.json)

![Measured excess visible emission versus delay, with the instantaneous and two-temperature curves. The second panel enlarges the separated pulses.](pulse-pair.png)

The selected windows give individual near/far contrasts from 16.255% to 19.934%. This span describes the published points. The paper gives no pointwise standard errors for this trace. The authors’ two-temperature curve lies 0.169 percentage points above the upper edge of that descriptive span. They chose the electron–optical-phonon coupling for the best fit to their dataset. Its value affects the curve shape. The common amplitude multiplier of about 0.2 cancels from the ratio. The 20.10% is read from this fitted curve. Reading the preprint rendering instead gives 18.438% observed and 20.068% on that curve. The primary score uses the journal rendering and keeps both signed misses. The vertical scale in the plot is normalized separately for each series to its own far-delay mean. [Journal figure](https://web.stanford.edu/group/heinz/publications/Pub172.pdf#page=3) · [Supplement, electron–phonon fit](https://arxiv.org/pdf/1006.5769#page=8) · [Comparison code](emission.py)

### A finite upper bound on pulse overlap

Assume coincident spatial footprints, additive absorbed irradiances, and the reported temporal profile for each pulse, $u(x)=\mathrm{sech}^2 x$, with $x=t/(19\,\mathrm{fs})$. For an instantaneous emission rate proportional to the $p$th power of irradiance, the integrated signal is proportional to $J(s)=\int [u(x)+u(x-s)]^p dx$. The dimensionless separation is $s=d/(19\,\mathrm{fs})$. The single-pulse power law then fixes the temporal exponent **under this instantaneous model**. The numerical prediction uses $p=5/2$ and midpoint integration from $-24$ to $s+24$. Doubling the bin density reproduces the quoted contrast.

The following bound covers **every exponent from 2 to 3**. For $0\le a,b\le1$, integrating the mixed derivative of $(a+b)^p$ gives $(a+b)^p-a^p-b^p\le 12ab$. Since $u(x)\le4e^{-2|x|}$, the overlap integral is at most $16(s+1/2)e^{-2s}$. Two isolated pulses contribute at least $2\int\mathrm{sech}^6 x\,dx=32/15$. The excess over those two pulses is thus at most $90(s+1/2)e^{-2s}$ as a fraction of their signal. The far-delay signal is at least as large as the isolated sum by convexity.

For each near delay, lower its plotted value by 0.5 fs to cover graphical rounding. In the bound, replace $e^{2s}$ in the denominator by the first 97 terms of its positive series and average the two rational upper endpoints. The near/far excess is **at most 1.630%**. This rules out this family on the published centres with a substantial margin. An uncharacterized optical tail or a different absorbed pulse profile would change the bound. The observation establishes a time-dependent material response conditional on the pulse preparation. Its duration and the amount of energy stored in each material component require their own measurements. [Finite calculation](emission.py)

## Can a heater predict the temperature of the illuminated coating?

Gu and Zhong deposited graphene dispersion on filter paper. A thermal camera measured the mean temperature of the test area, first with a ceramic resistor pressed against the paper, then with the resistor removed and a 34 mW continuous 980 nm laser incident on the sample. Their heat yield is $H_E\Delta T_L/(P_L A)$, with electrical thermal conductance $H_E$ and optical absorptance $A$. This transfer assumes the same thermal conductance under electrical and optical heating. At steady temperature the measurement determines a **power**. Their quoted uncertainty propagates calibration and instrument terms using supplementary Eq. S15. The reported yield is **10.4 percentage points below unit conversion**, or 2.34 times the quoted uncertainty. Both unit-conversion predictions share this residual. [Article](https://doi.org/10.1038/s41377-023-01167-6) · [Supplementary Fig. S10e–h and equations](https://pmc-oa-opendata.s3.amazonaws.com/PMC10188530.1/41377_2023_1167_MOESM1_ESM.docx)

Two calibrations read from Fig. S10 affect the result.

- **Optical input.** Panel g prints 86.74% absorptance. The two curves at 980 nm give about 12.80% reflected and 3.65% transmitted, hence **83.54%** absorbed. Including the nearby trace widths gives 83.31–83.78%, rounded outwards. This is a graphical reading range.
- **Heater input.** In panel f the five plotted powers are 35.59–35.73% of the drive powers in panel e. Equation 3 gives $r/(2r+2h)=25/66$, or **37.88%**, if the full 2.5 mm radius is in contact and the thickness is 0.8 mm as reported. The five plotted points give a slope of 3.578 mW/K, close to the printed 3.59 mW/K. Applying the geometrical share to the same five inputs gives **3.802 mW/K**. The effective contact area and the optical correction used in the original reduction remain unresolved.

The headline efficiency and printed inputs imply a temperature rise of 7.361 K. Holding that implied rise fixed and applying both alternative inputs gives **98.51%**. This reconstruction reuses the reported yield to infer the rise. An independent reading of panel h, using the median late temperature minus its own starting level, gives **7.123 K**. The full stroke and window span is 6.626–7.731 K. These are reconstructions of the same experiment. The published uncertainty belongs to the authors’ reduction.

| Unit-conversion calculation | Predicted rise | Prediction minus 7.123 K | Yield from the plotted thermal rise |
| --- | ---: | ---: | ---: |
| Printed absorptance and slope | 8.215 K | +1.092 K | 86.70% |
| Read both optical curves, use printed slope | 7.912 K | +0.789 K | 90.02% |
| Use heater dimensions, retain printed absorptance | 7.757 K | +0.635 K | 91.82% |
| Read both optical curves and use heater dimensions | 7.472 K | +0.349 K | **95.33%** |
| Same two inputs, retain the fitted heater offset within the calibration range | 7.911 K | +0.789 K | **89.44%** |
| Same two inputs, constrain electrical fit to pass through zero | 7.841 K | +0.718 K | 90.84% |
| Interpolate between bracketing electrical steps | 7.907 K | +0.784 K | 89.98% |

The first four calculations use the slope in the paper’s transfer equation. The free heater fit using the stated dimensions has an intercept of −1.67 mW. Keeping both its slope and offset within the measured heater range puts the inferred yield at 89.44%. The last two rows use a fit through the dark origin or interpolate between measured points. These alternatives show how the choice of baseline affects the result. The interpolation infers the heat-equivalent power at the observed temperature separately from the temperature at the absorbed power. The optical 20–80% rise takes about **25 s**, against **33–36 s** for the five heater steps. Each curve uses its own plateau in this timing check. These records cannot resolve a 65 ps window. Direct calibration of power reaching the sheet, the actual reflectance and transmission at the working fluence, and heat lost between gate and readout would resolve the ambiguity on the target assembly. [Figure readings](figure-s10.json) · [Calibration reconstructions](study.py)

## How much of the clock interval is determined?

Even an exact steady heat yield leaves the time of escape open. Let $F(t)$ be the absorbed fraction since illumination began. Suppose a fraction $\eta$ enters the observed thermal degrees of freedom immediately, and the rest leaves the assembly after a fixed delay $\ell$. The cumulative outward energy is $(1-\eta)F(t-\ell)$. In units of the full dose the total still inside is $F(t)-(1-\eta)F(t-\ell)$ before any common thermal loss. Adding the same heat-loss history to both preparations preserves their difference.

Take $\ell=0$ or one empty arm light time. Both passive rules feed exactly the same heat meter and eventually send exactly the same energy out. Inserting 0.896 purely as an illustration, they differ at midpoint by **5.20 percentage points of full deposited energy** for the symmetric pulse and **1.388 points** for the later pulse. At the clock deadline they differ by **10.4 points**. Transferring the coating yield or the mica emission fraction to the freestanding frame would choose between such histories without observing the required energy. The deciding data are still a matched interrupted exposure for each pulse and a bounded energy account through the deadline. [Whole-assembly protocol](../heat.md) · [Executable counterexample](study.py)

## Reproduction

From the repository root, the two commands below the tests print the measured values, signed comparisons and calibration details using the standard library. The verdicts appear inside each JSON report.

~~~sh
python3 -S -m unittest simulator.test_photothermal_drive simulator.test_drive_heat
python3 -S -m foundations.local_dynamics.contact_clock.recoil.driven.absorbing_drive.photothermal.study
python3 -S -m foundations.local_dynamics.contact_clock.recoil.driven.absorbing_drive.photothermal.emission
~~~

To reproduce the transcriptions, put the linked Gu supplement, Lui preprint and journal PDF in `build/drive-heat/transfers/` as `gu-supp.docx`, `lui.pdf` and `lui-journal.pdf`. The extractor checks the file hashes. It reads native Fig. S10 pixels, the preprint Fig. 1b markers, and the data and reference paths in both versions of Fig. 3. Calibration, ink width and uncertainty in the physical measurements are separate. [Graph extraction](digitize.py) · [Preprint PDF](https://arxiv.org/pdf/1006.5769) · [Journal PDF](https://web.stanford.edu/group/heinz/publications/Pub172.pdf)

~~~sh
uv run --with numpy --with pillow python -m foundations.local_dynamics.contact_clock.recoil.driven.absorbing_drive.photothermal.digitize build/drive-heat/transfers/gu-supp.docx
uv run --with pymupdf --with numpy --with pillow python -m foundations.local_dynamics.contact_clock.recoil.driven.absorbing_drive.photothermal.digitize --emission build/drive-heat/transfers/lui.pdf --journal build/drive-heat/transfers/lui-journal.pdf
uv run --with matplotlib python -m foundations.local_dynamics.contact_clock.recoil.driven.absorbing_drive.photothermal.figure build/drive-heat/transfers/pulse-pair.png
~~~
