# Four light intersections from local exchanges

A finite network of adjacent shells reproduces this spherical branch through local exchanges of bits and excitations. With the source mass fixed and three areal radii of $1.50$, $1.55$ and $1.60R_s$, the prepared network predicts the fourth at **$1.5470603500R_s$**. Its outside clock counts **1,383.087515 ticks** per round trip. The solver uses the exchanges themselves to calculate clock rates and travel times. The independent Schwarzschild solution supplies the comparison. The quoted digits describe the refinement limit. A direct finite experiment with 100,000 radial steps per $R_s$ locates the reversal in arrival order between $1.54706$ and $1.54707R_s$. [Finite records](results/finite.csv) · [Limit and signed comparison with GR](results/limits.csv)

The answer depends on how the network prepares its angular links. A fixed site always participates in the probe exchange. At a gated site, the source load can occupy some of the available modes. With timed relays, holding fixed the number of sites, the available capacity, the mass and the local exchange amplitudes, a second arrangement gives **$1.5448446533R_s$** and **1,630.325137 ticks**. Both arrangements give the same leading relativistic Mercury orbit. This identifies a microscopic choice with a strong-field consequence that Mercury cannot resolve at the order tested. [Derivation](derivation.md)

## What the exchange does

1. **Establish the load.** The number of radial connections grows like the area of a sphere in the unloaded graph. Neighbours exchange conserved load bits. The source supplies a fixed current and the distant boundary accepts it. The stationary occupied fraction falls as $1/r$ by local current balance. The absolute conversion from source mass to current uses the Newtonian gravitational scale. [Finite build-up from empty shells](results/load.csv)
2. **Count clocks and transfers.** A local oscillator exchanges one excitation between a fixed site and a group of available sites. Adding the indistinguishable exchange amplitudes gives a rate proportional to the square root of the available fraction. Transferring between two groups supplies one such factor at each end. We follow pulses relayed after each complete transfer. The same oscillator times a pulse sent around the shell to determine its circumference. [Local contact and clock rules](derivation.md#one-clock-contact-and-two-transport-contacts)
3. **Prepare the angular order.** Each ring has equal numbers of fixed and gated sites. On each preparation step a gated role moves one place if that neighbour is empty of a gated role. After at most $m-1$ steps on a ring with $2m$ sites, the roles alternate. This follows for every initial arrangement. A reversible implementation stores the moves in initially clean bits. Simply minimizing the energy of the coherent exchange favours a different arrangement. [Finite ordering proof and energy control](derivation.md#which-local-rule-selects-the-order) · [Eight-site example](results/preparation.csv)

**Continuous propagation.** With every link active at once, a long modulation on the alternating ring has angular speed $cf$ and local radial speed $cf^2$ in flat-calibrated shell coordinates, where $f$ is the local clock rate. A bound on the full transfer through the varying radial load gives the same limiting pulse delay and fourth radius as timed relays. For the grouped ring the continuous wave instead gives a minimum measurable radius of $1.57950R_s$, above two of the three input stations. This carrier also gives a distinct shadow prediction. [Derivation with all links active](derivation.md#when-every-link-stays-active) · [Finite propagation errors](results/wave_transfer.csv)

The construction assumes spherical connectivity, a stationary load maintained by a calibrated source, symmetric coherent contacts, and a local rule preparing the angular roles. The graph supplies a reference sequence for exchanges and a flat calibration of angles and lengths. It derives a radial clock and a measured circumference under those assumptions. The agreement is with the smooth spherical limit of the Hajduch edge law. Deriving these probe excitations, the angular preparation and the moving gravitational source from one microscopic law remains open. At zero available sites, transfer through that contact stops in both directions. A collapse calculation would also have to establish what infalling matter and every other signal can do at that boundary. Identifying a global event horizon further requires a specified future exterior in which to decide which signals can ever escape. [Earlier moving-cloud and event-horizon tests](../README.md)

Whitten proposes a local pacing field tied to a computational budget. Sharma allocates propagation among motion, field deformation and internal evolution. The bit exchanges, projected quantum contacts and angular preparation tested here are explicit project hypotheses. The familiar $0.8c$ example fixes a moving inertial clock's rate at $0.6$ in special relativity. It supplies no rule for the order of sites around a gravitating source. [Whitten's reference equations](https://causalbudgetframework.com/referencetable.html) · [Sharma's proposal, §6.1](https://www.vijayshankarsharma.com/papers/p22/time-identifying-the-cause-and-effects-and-unifying-general-and-special-relativity.php)

## What the measurements distinguish

| Observable | Alternating angular sites | Same sites grouped, timed relays | Comparison |
| --- | ---: | ---: | --- |
| Fourth light intersection | $1.5470603500R_s$ | $1.5448446533R_s$ | Smooth Hajduch and GR give $1.5470603500R_s$ |
| Elapsed ticks at $1.60R_s$ after reflection at $1.50R_s$ | 1,383.087515 | 1,630.325137 | Ideal clock at 4,000 ticks per $R_s/c$ |
| Mercury range forecast, 220 held-out passes | 1.99 m RMS | 1.99 m RMS | GR gives 1.99 m under the same first-post-Newtonian propagation |
| Spherical shadow diameter relative to Schwarzschild | 0% | +3.57535% | Sgr A* inferences are $-8\%\,[-17,+1]\%$ and $-4\%\,[-14,+5]\%$, using two mass-to-distance priors |

**Laboratory exchange.** Fink and colleagues measured the splitting of a microwave resonator coupled to one, two or three qubits. The three individual couplings in their Table I calibrate the scale. On the nine two- and three-qubit markers recovered from Fig. 5, the exchange calculation and the Tavis–Cummings reference both have a **0.654 MHz RMS residual**. The authors give no individual statistical errors for these markers. This tests the coherent sum at one contact. The arrangement of gravitational relays is an additional hypothesis. [Extracted markers](data/fink_fig5.csv) · [Paired residuals](results/collective_qubits.json) · [Fink et al.](https://arxiv.org/abs/0812.2651)

**Mercury.** The range calculation propagated all four angular constructions with the project's MESSENGER analysis. Each distinct force law calibrates its own six initial-state components and one range bias on 593 early passes. The later 220 passes form a retrospective test using JPL’s reduced ranges to Mercury’s center. Making every angular endpoint gated gives **17.027 km RMS** on the 220 late passes. Making every endpoint fixed gives **17.030 km RMS**. The balanced rings both give $\beta=\gamma=1$, a spherical solar perihelion advance of 42.98 arcseconds per century, and the same range forecast with the independently supplied solar shape and DE430 perturbing bodies. Applying this comparison requires the metric action for test matter and oblique light and the shared many-body extension. The external ephemeris supplies the other solar-system bodies. [Signed forecasts](results/mercury.csv) · [Calibrations and scores](results/mercury_summary.json) · [JPL data, uncertainties and split](../../orbits/mercury/README.md) · [Park et al. perihelion measurement](https://dspace.mit.edu/entities/publication/376acd74-0228-439d-ba96-2fef07d91acf)

**Sagittarius A*.** The EHT measured a bright-ring diameter of $51.8\pm2.3$ microarcseconds. Its published fractional **shadow** diameters also use plasma and image calibrations and stellar-orbit mass-to-distance priors. For a nonrotating, effectively absorbing interior and the common oblique-ray extension, the grouped prediction lies inside the Keck-based 68% interval and above the VLTI-based interval. With continuously active links the grouped prediction rises to **+9.65%**, above both 68% intervals. The alternating prediction lies inside both intervals for either carrier. The priors use the same EHT image data. The comparison uses the collaboration’s published inferences and assumes zero spin. The EHT’s separate accretion-model comparison disfavors zero spin within its model library. [Two signed comparisons](results/shadow.csv) · [EHT results, Table 1](https://pure.uva.nl/ws/files/77433555/First_Sagittarius_A_Event_Horizon_Telescope_Results_I.pdf#page=8) · [EHT ring-to-shadow calibration](https://eventhorizontelescope.org/publications/first-sagittarius-event-horizon-telescope-results-vi-testing-black-hole-metric)

![Eight-site rings with different order and three shadow predictions against the common EHT data with two mass-to-distance priors](results/rings_shadow.png)

An extension to a falling source now gives the last ordinary flash at surface tick 195,000. The surface clock crosses the Schwarzschild radius at tick 195,940.51. A single port at tick 196,000 can still communicate with a detector at 100 Schwarzschild radii because alternate site phases reverse the propagation direction. [Moving source, clock and detected signals](../falling_exchange/README.md) · [Independent dust benchmark](../README.md#what-the-two-clocks-record)

## Reproduce

From the project root, the theoretical records and both measured fixtures run with the Python standard library.

~~~sh
python3 -S -m unittest simulator.test_shell_exchange
python3 -S -m gravity.spherical_collapse.exchange.records --out build/shell-exchange
python3 -S -m simulator check --case collective-qubit-coupling --json > build/shell-exchange/collective_qubits.json
python3 -S -m simulator check --case sgr-a-shadow-size --json > build/shell-exchange/sgra.json
cmp build/shell-exchange/limits.csv gravity/spherical_collapse/exchange/results/limits.csv
~~~

The optional independent marker extraction requires Poppler's pdftocairo and the identified arXiv PDF. The program checks its SHA-256, extracts the twelve drawn measurements and calibrates the vertical scale on the four labelled ticks. [Extraction code](spectra.py)

~~~sh
curl -fLsS https://arxiv.org/pdf/0812.2651 -o build/shell-exchange/fink.pdf
python3 -S -m gravity.spherical_collapse.exchange.spectra build/shell-exchange/fink.pdf build/shell-exchange/fink_fig5.csv
cmp build/shell-exchange/fink_fig5.csv gravity/spherical_collapse/exchange/data/fink_fig5.csv
~~~

Use the Mercury study's astronomy environment, kernels and reconstructed light-time table for the orbit fits. The tighter run halves both step settings. Its largest changes across all dates are 0.25 m for the both-gated ring and 0.44 m for the both-fixed ring. [Shared environment and inputs](../../orbits/mercury/README.md#reproduction)

~~~sh
build/mercury-env/bin/python -m gravity.spherical_collapse.exchange.mercury --kernels build/mercury --out build/shell-exchange
build/mercury-env/bin/python -m gravity.spherical_collapse.exchange.mercury --kernels build/mercury --out build/shell-exchange/finer --step 0.375 --spacing 0.125
build/mercury-env/bin/python -m gravity.spherical_collapse.exchange.figure build/shell-exchange/rings_shadow.png
~~~
