# Can the collision put enough excitation into both hydrogen orbitals?

The directional photon follow-up scores the directly counted quench-to-prompt ratios, two polarization experiments and the later absolute 2p scale. The 80° and 100° measurements bound the strength that a revised collision must supply. [Measurements and angular constraints](../prompt_light/README.md)

One extra local exchange recovers the measured 2s/2p ratio at **40°**. The earlier finite collision gives 0.3423, the revised collision gives **0.3884**, Williams measured **0.422 ± 0.042**, and Kingston's calculation gives 0.408. The same change keeps the two earlier ratio passes, all 28 reserved 50 eV counts, six electron ratios and every previously reference-passing photon component on the primary target. It still gives too little excitation at 100°. [Williams, Table 2](https://doi.org/10.1088/0022-3700/14/7/014) · [Measured scores](data/results34.json)

![Orbital ratio as a function of angle and independent metastable hydrogen yield at three energies](hydrogen-readings.png)

## What changed in the collision

An incoming electron can leave hydrogen in its ground state, excite either of its second-level orbitals, or put energy into another channel. The earlier reciprocal interaction allowed a second-level orbital to exchange amplitude with those other excited channels. The new primary trial also allows the excited 2s and 2p orbitals to exchange amplitude directly inside the same 28-Bohr-radius sphere. A single real strength sets all those exchanges. The prior finite coupled-channel calculation provides the incident state, the orbital matrix elements and the detector's distant-field correction. The proposed computational dimension and gravitational potential have yet to determine those inputs from a common law. [First protocol](protocol.txt) · [Finite encounter](contact.py) · [Material matrix](dipole.py)

Two alternatives locate the cause of the residual. One rotates only 2s and 2p after the frozen reciprocal collision, using a second encounter strength. The other lets the ground state supply excitation during the same encounter. Its outgoing elastic amplitude pays for the transferred probability. We calibrated the strengths on 25 helium-normalized angular readings at 100 eV. The 50 and 54.4 eV results were known when the mechanisms were designed and supplied no fitted parameters. [Ground-state protocol](elastic-protocol.txt) · [Calibration experiment](https://doi.org/10.1103/PhysRevLett.82.3980)

| Primary 34-orbital target | 54.4 eV sum at 100° | 2s/2p at 100° | Integrated 2p | 50 eV counts within two bars |
| --- | ---: | ---: | ---: | ---: |
| Williams measurement | 0.00601 ± 0.00059 | 1.78 ± 0.24 | 2.79 ± 0.24 | |
| Earlier reciprocal contact | 0.004442 | 1.321 | 2.351 | 28/28 |
| Simultaneous excited-state exchange | 0.004430 | 1.378 | 2.374 | 28/28 |
| Subsequent 2s–2p exchange | 0.004292 | **1.604** | 2.373 | 28/28 |
| Simultaneous exchange including ground state | 0.004411 | 1.293 | 2.359 | 28/28 |
| Kingston et al., as printed by Williams | 0.00698 | 1.73 | 2.8526 | |
| Optical calculation of Bray, Madison and McCarthy | 0.00553 | 0.837 | | |

The sum has units of Bohr radii squared per steradian. The integral has units of Bohr radii squared. Williams printed two-standard-deviation widths. The subsequent exchange brings the 100° ratio into its band and loses one of the six electron ratios, the 60° real photon correlation and the 8° Stokes control. A continuous-strength check excludes all three new families on both target spaces over the specified interval from −1 to +1. It asks for the 100° sum and ratio together with just the independently measured 50 eV count at 67°. The 34-state ground donor required a second subdivision to resolve the last possible interval. [34-state enclosure](data/strengths34.json) · [36-state enclosure](data/strengths36.json) · [Optical reference](https://doi.org/10.1103/PhysRevA.41.5916)

The ground donor does repair a calibration failure. All 25 central readings now have an inverse on the original increasing branch on each target. Their median strength is +0.02077 on 34 orbitals and −0.00308 on 36. Five and six lower statistical endpoints, respectively, still lack an inverse. We keep the separately specified joint fits, +0.01690 and +0.00628, and both pixel envelopes. On the primary target the single-step excited-state exchange passes 16 of 17 measured 2006 angular readings and all three integrated n = 3 readings. The independently calibrated 36-state target passes all 17 and three totals and misses the older 140° photon reading. [34-state calibrations](data/fit34.json) · [36-state calibrations](data/fit36.json) · [Second target and transferred strengths](data/results36.json)

## Why merely redistributing the existing excitation fails

Williams measured the integrated 2p strength separately. Its lower edge is 2.55. The 11 measured angular sums and ratios also require a positive integral in 2s. On the 34-orbital reciprocal collision the two orbitals together can supply **at most 2.55567** under any spin- and angular-momentum-preserving rotation of their outgoing amplitudes before the detector completes them. With those partial-wave capacities the measurements require **at least 2.60801**. On the 36-orbital collision the corresponding bounds are **2.58916** and **2.60803**. Rotating the completed waves gives a separate exclusion on each target. This identifies the part of the law that needs to change. The collision must alter how much excitation reaches these states, or how the angular channels are populated upstream. [Derivation, assumptions and margins](bound.md) · [Numerical witnesses](data/supply.json)

## What the separate quench experiment says

Kauppila, Ott and Fite recorded light from long-lived atoms after an electric field made them emit. Their detector counts direct 2s excitation plus cascades. Their effective response is the integrated 2s cross section plus **0.23 times** the integrated 3p cross section. We solved the additional nominal 55 eV collision at all 113 angular momenta on each target. The calibrated log axis places the point at about 55.35 eV. The 54.4 eV Williams configuration is a separate calculation. [Public author report, Eqs. 7 and 9 and Fig. 6](https://ntrs.nasa.gov/api/citations/19700001322/downloads/19700001322.pdf#page=35) · [Journal paper](https://doi.org/10.1103/PhysRevA.1.1099)

| Nominal energy | Measured yield, one statistical bar | Finite primary | Curtin close coupling | Published Born curve |
| --- | ---: | ---: | ---: | ---: |
| 55 eV | 0.08677 (+0.00361, −0.00400) | 0.08977 | 0.08929 | 0.14211 |
| 100 eV | 0.06628 (+0.00380, −0.00351) | 0.06826 | 0.06819 | 0.08531 |
| 200 eV | 0.04714 (+0.00283, −0.00263) | 0.04383 | 0.04317 | 0.04724 |

Units are π times the Bohr radius squared. Both the finite contact and contemporary convergent close coupling pass all three two-bar comparisons. The original Born curve passes the 200 eV comparison. The raw finite collision also passes all three, so the data give little leverage to select the extra encounter. The experimental absolute scale uses a prompt-light reference normalized to Born at 200 eV. Both reference cases reuse the same three observations. All three nominal finite verdicts survive the specified pixel uncertainty. Both source endpoints of each CCC energy bracket pass on the central plot extraction. Allowing all endpoint and pixel choices together makes the CCC verdicts sensitive at 100 and 200 eV. [Data and source conventions](reproduction.md) · [Independent CCC archive](https://atom.curtin.edu.au/ccc-db/index.html) · [Signed scores](replay.json)

The quench data also test a simple repair. Multiplying every predicted excitation cross section by the same factor would require **at least 1.0743** to bring the 34-orbital 2p integral into Williams's band. The quench readings allow **at most 1.0471**, rising only to **1.0667** if all plotted marks move in the most favorable directions. On the 36-orbital target those two requirements overlap narrowly. On both targets the factor required by the 100° sum exceeds even the widened quench limit. This test assumes an energy-independent gain and the two experiments' nominal absolute calibrations. [Measured gain intervals](data/gain.json) · [Calculation](gain.py)

The standards disagree on the remaining first-priority measurement. For the integrated 2p strength at 54.4 eV, Kingston gives **2.8526**, inside Williams's **2.79 ± 0.24**. The independent Curtin tables give **2.2719** by interpolation. Even the larger adjacent tabulated value is only 2.298. The finite primary gives **2.3737** while accurately reproducing the measured metastable yield. The most discriminating follow-up is the **prompt 2p light**. Predict its directional emission and the measured quench-to-prompt ratio using the same collision, photon acceptance and cascade bookkeeping. That ratio can test whether the pressure to increase 2p comes from the collision or the absolute optical scale. Williams's integrated result stays an open test with its original calibration. [Resolved integrals and both CCC brackets](data/integrated54.json) · [Experimental ratio, Fig. 4](https://ntrs.nasa.gov/api/citations/19700001322/downloads/19700001322.pdf#page=33)
