# J1757 timing archives and receiver drift

**17 December 2026.** The [Pulsar Portal](https://pulsars.org.au/fold/MeerTIME/J1757-1854/) supplied [35 original ToA ZIPs](portal/) from the [36 observation pages](meerkat.csv). The portal explicitly disabled downloads for the 8 March 2019 project. Keep its plotted data. The archives cover 21 of the 22 plotted MeerKAT visits plus seven additional recordings. The Green Bank visits still require another source. Keep the private inputs separate from any public release. The Brain browser profile for this service is `pulsars.org.au`. It retained the authenticated session after closing and reopening. Credentials do not belong in the repository.

A recording can contain several times-of-arrival files, timing ephemerides and a pulse template. They sample the same photons. The [portal disclaimer](https://pulsars.org.au/data-disclaimer/) describes the 32-channel reductions with one time integration. Even the two 17 March 2024 recordings give only two integrations for a visit with 301 distinct plotted points. The TPA reductions of 4 November 2023 have no accompanying RelBin timing files in those two ZIPs. Retain the original project labels and uncertainties. Credit [MeerTime RelBin](https://arxiv.org/abs/2102.05160), the source projects used, and the Pulsar Portal (Bailes et al. 2026, in preparation) per the [data usage policy](https://pulsars.org.au/data-usage/).

[Follow-up on whole rotations, phase transfer across receivers and the training-only drift study](phase-transfer.md)

## What the first jobs found

* The [archive audit](portal_readout.py) checked all downloaded ZIPs on the nodes. It matched frequency and channel within each recording, differenced the arrival estimates in µs and predicted each withheld quarter of the band. It compared a constant, an inverse-square term and an additional inverse-fourth term at assumed error correlations 0, 0.5, 0.9 and 0.99. **Resolve the pulse number first.** All eleven matched S1 PTA versus RelBin pairs and three of fourteen L-band pairs flag at least one absolute difference above 10 ms. This is close to half the rotation period. Inspect phase conventions, clock corrections and template alignment before interpreting the scores. Preserve the unadjusted differences. No publication timing solution has been replicated with these files.
* The [drift calculation](drift.py) uses the [existing Figure 2 evidence](nine_year.md), separately from the portal archives. It compares a fixed moving signal with a free orbit trained outside each withheld visit, band or 365.25-day block. Drift levels from zero to one release a fraction of the weighted linear trend after removing a visit offset. From one to two the same operation releases quadratic curvature after removing the slope. For a normalized drift direction and Gaussian variance v the fraction is v/(1+v). Compare scores within each level only.
* At 13.85 kpc with the retained calibration and geometry 4, 90 of 129,067 eligible alternating settings and 53 of 129,047 GR settings pass the visit screen and all three predictive comparisons at level one. **Zero in either group** survive every tested level from 0.9 to 1.1. The drift sensitivity affects both advances. The fit reuses published calibration and the number of grid settings carries no probability interpretation.
* [The next batch](distance_drift.py) crosses 108 stellar structures and four geometries with the original five advance prescriptions, both calibrations, nine spin offsets and 513 shape values. For each of three Galactic corrections, evaluate the three published dispersion markers by interpolation and the 0.05 kpc grids on 8.25–8.75 and 12.10–16.20 kpc. Preserve disconnected ranges. Compare the two original distances under the original Galactic correction to the preceding study first. The large batch uses the same graphic as the drift calculation. It cannot settle the missing temporal resolution of the portal data.

## Scheduler handoff

| Study | ID | Pinned revision | Evaluation |
|---|---|---|---|
| action-drift | `6f54f993f6e043b6a156de52d4e9ef5e` | `09851856a4c6facf4320fe2a976e66a28932866e` | `7d00dd7d32ab4a5f94ee53c72ac256b8` |
| portal-readout | `85464f7d5c2f40a9ba5a86fd5b925ac9` | `34f328371fc3500b472518b9d4c7bf5b8985e855` | `b35e03252e7c4bbba8e638978426bc8f` |
| action-distance-drift | `7d94b47c11614340bfa878882a3e3400` | `4d9ddc010d7060c712b63adc74bf90edb75c2467` | `3b86dfd326ce4aaaad102badc7fe3298` |

The first 109 and 36 jobs completed. Independent checks `ec4491dc9590401ba4ec175d61cb7fd8` and `faba8a86ff1a40119ab168b6b842ad8c` passed on the respective drift revisions. The [433-job study](https://scheduler.invalid/?study=7d94b47c11614340bfa878882a3e3400#studies) includes its final reduction. Collect through the controller. Run all subsequent calculations on the nodes.

~~~sh
python3 -S -m rip_queue.client studies
python3 -S -m rip_queue.client studies 7d94b47c11614340bfa878882a3e3400
python3 -S -m rip_queue.client fetch 3b86dfd326ce4aaaad102badc7fe3298
python3 -S -m rip_queue.client fetch 7d00dd7d32ab4a5f94ee53c72ac256b8
python3 -S -m rip_queue.client studies 85464f7d5c2f40a9ba5a86fd5b925ac9 --fetch
~~~
