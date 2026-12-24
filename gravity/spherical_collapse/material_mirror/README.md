# Can matter send a signal through the ordinary-light horizon?

The contact geometry determines whether a signal gets through. A transition that keeps falling while it emits at $0.72735R_s$ can excite the carrier whose phase alternates between neighbouring sites. With identical proper emission and detection frequencies, a passive receiver at $100R_s$ collects **4.76%** of a one-site excitation in the specified time window. With balanced two-site contacts at both ends it collects **0.0263%**. Each exceeds the zero count for leaving the source unexcited. These are predictions for specified apparatus on a finite mesh. The physical issue is whether ordinary matter in a gravitational vacuum has access to these contacts. Microwave experiments measure analogous electrical contacts. [All 34 moving-source runs](results/falling.csv) · [Laboratory observations and conventional predictions](../../../quantum/energy_exchange/directional_scattering/README.md)

## What one clock sees outside

A supported station at $1.60R_s$ sends a pulse towards a passive resonator at $1.50R_s$ and measures the returning power. A resonator attached to one site on the normally inward channel sends the pulse back on the fast, alternating carrier. A resonator wired evenly to two adjacent sites on each channel, with the two radiation rates matched, sends it back on the ordinary outward carrier. Both calculations keep the radial bonds intact. Reflection and its phase follow from the material oscillator's equation of motion. The source and receiver each have a finite response time. [Contact and scattering derivation](derivation.md#an-exterior-mirror-on-an-intact-guide)

For these two echoes the drive on every bond comes from a shell current balance with one input mass and a vacuum outer boundary. The exact stationary loads have a finite common denominator. Rounding them independently to a more practical 4,096 slots per shell changes either peak by less than 0.002 station ticks at the finest spacing. The wave calculation uses numerical amplitudes in both runs. [Finite field construction](derivation.md#an-exterior-mirror-on-an-intact-guide) · [Exact-count and rounded-count comparisons](results/echoes.csv)

| Mirror and selected receiver | Propagation alone, station ticks | Peak at 2,048 links | Peak in long-wave response | Fraction of incident energy recorded in gate, 2,048 links |
| --- | ---: | ---: | ---: | ---: |
| One site, alternating receiver | 271.669 | 312.574 | 312.508 | 0.85003 |
| Matched two-site contacts, ordinary receiver | 1,383.088 | 1,425.011 | 1,423.927 | 0.85001 |

Clock zero is the maximum of the incident pulse in the station's input line. The reported peak uses the coherent difference between mirror-on and mirror-off fields. The table's energy is directly available from the mirror-on power. The mirror-off background contributes less than $2\times10^{-11}$ of the incident energy in these two gates. The computed peak difference is **−1,112.44 station ticks** on the finest grid and **−1,111.42 ticks** in the long-wave response. Material storage shifts both peaks by about 41 ticks in the long-wave limit. Narrowing or broadening the material line changes these delays. The station counts 4,000 ticks per unit of proper time, and the time unit is $R_s/c$. [Pulse shapes](results/waveforms.csv) · [Grid, bandwidth and linewidth checks](results/echoes.csv) · [Independent flight integrals](../falling_exchange/results/mirror.csv)

![Returning power at one exterior clock and the late excitation collected by two detector geometries](results/material_echo.png)

The bare couplings matter even at the centre of the line. Giving both channels equal capacitors at $1.50R_s$ returns only one third of the monochromatic incident power on the ordinary carrier. The simulated finite pulse deposits 28.31% in the ordinary gate at 512 links. For a one-site mirror, changing only the receiver from an odd to an even contact on the same rail reduces the fast-gate energy from 85.00% to $3.00\times10^{-6}$ of the input. The one-site mirror delivers exactly zero to the disconnected ordinary outward rail. [Scattering and loss controls](results/echoes.csv)

## A source that continues to fall

The dust surface starts at rest at $10R_s$ and passes $R_s$ at source tick 195,940.51. At tick 197,000 an initially excited material transition couples for 31.24 of its proper clock ticks on the 16-cell-per-radius mesh. Its radius falls from 0.727353 to 0.718506 during emission. Every active source electrode stays below $R_s$. The far detector is a resonant oscillator with a continuous output at $100R_s$. We integrate its output through $140R_s/c$ of network time, about 557,193 receiver ticks after the emission event in the network synchronization. The inner drain, any far drain, residual field, detector storage and excitation left in the source are all included in the balance. [Emission and readout equations](derivation.md#preparing-and-counting-a-late-excitation) · [Finite moving-clock benchmark](../falling_exchange/results/moving_clock.csv)

| Moving emitter and readout | Carrier setting | Fraction collected by deadline |
| --- | --- | ---: |
| One site → odd pair along guide | Equal local clock frequencies, 4,000 cycles per proper time unit | 4.7630% |
| Even pair → even pair along guide | Same local frequencies | 0.02634% |
| One site → odd pair along guide | Tuned to zero relative detuning | 5.0740% |
| One site → even pair along guide | Tuned | 0.15497% |
| One site → even pair at guide end | Tuned | 5.7369% |
| One site → odd pair at guide end | Tuned | 5.7374% |

The first row leaves 76.94% in the inner drain, 5.95% in the emitter and 12.35% in the guide and receiver. The source's accumulated detuning relative to the supported receiver is 0.791 rad. Emission only 59.49 source ticks after crossing gives 5.176% in the same detector at the same local frequencies. A termination changes the local field into a standing wave. At an open end the even and odd electrodes have exactly equal monochromatic response under the assumptions of the derivation. Equal responses in frequency can give slightly different counts at a finite deadline. [Endpoint proof](derivation.md#why-an-even-receiver-can-see-the-fast-pulse) · [Full loss and refinement records](results/falling.csv)

The probabilities depend on the protocol. At tick 197,000, doubling the tuned detector width from 4 to 8 increases the one-site to odd bulk count from 5.07% to 8.22%. Halving it gives 2.79%. At 32 cells per radius, with approximately the same proper gate duration as at 16, the tuned one-site to odd count is 2.87% and even to even is 0.0080%. The physical electrode footprint and emitted spectrum vary with mesh spacing. The largest numerical imbalance across the 34 runs is $5.5\times10^{-6}$ of one excitation. A distinct integer calculation with an instantaneously prepared even pair and repeated terminal captures encloses the collected probability in **[2.3164%, 2.3806%]** at 16 cells per radius. This enclosure applies to that preparation and readout. [Certified finite records](results/detection.csv) · [Rounding and boundary assumptions](derivation.md#preparing-and-counting-a-late-excitation)

## What this establishes about a horizon

A single capacitive interaction law allows both kinds of exterior echo and admits a detectable late message under the assumed coupling to the radial field. In the continuing isolated exterior used here, the station at $100R_s$ can relay a count to arbitrarily distant ordinary receivers. A universal event horizon would require every physically accessible signal from inside it to be unable to reach that exterior. This candidate fails that test at $R_s$. The simulation traces the first finite trip. Mercury and S2 constrain the smooth exterior far from this boundary. The circuit measurements constrain how actual electrodes add field amplitudes at microwave wavelengths. The microscopic coupling of charged matter to the proposed gravitational vacuum is still unknown. Whitten's and Sharma's budget proposals motivate the horizon question. The rail dynamics and the assumed material contacts here are specific to Hajduch. [Mercury ranging](../../orbits/mercury/README.md) · [S2 spectra](../../orbits/s2_redshift/README.md) · [Comparison of the three proposals](../../../foundations/process_budget/horizons.md#what-the-three-budgets-supply)

As a weak-field control we repeated the rational all-edge calculation and the orbital integration, and checked the archived 813 MESSENGER observations against the public JPL file. The 593 early passes set the orbital calibration. On the 220 reserved passes both smooth Hajduch and GR give a signed mean of −0.159 m and RMS of 1.985 m. The replay reproduces every archived residual at its stored precision. This tests the same ordinary exterior used to motivate the collapse question. [Mercury field derivation and range uncertainties](../../orbits/mercury/README.md) · [JPL's original reduced tracking data](https://ssd.jpl.nasa.gov/dat/planets/messenger.txt)

The next decisive target is to derive **which vacuum field an ordinary charge samples at neighbouring sites** from its conserved current. At fixed physical bandwidth a one-site coupling gives equal local emission rates to the smooth and alternating branches, even as the mesh is refined. A balanced neighbouring pair suppresses the alternating branch quadratically in spacing. A derivation that fixes the spatial weights, their physical length scale and their behaviour at material boundaries would decide which limit describes real matter. It can be checked against the passive circuit emission data before applying it to the collapse. [Fixed-band result](derivation.md#one-transition-and-two-electrodes) · [Finite electron current](../../../quantum/electron_current/README.md)

The [charge-current and atomic-width study](../../../quantum/electron_current/radiation/README.md) derives two material contacts from individual electric bonds. It replays this detector with both, treats free-atom recoil separately, and uses hydrogen and helium-ion measurements to constrain an additional light channel.

## Reproduce

Run from the project root. The exact contact and measured-data fixtures use the standard library. The propagation and figure commands use the [pinned numerical environment](../falling_exchange/README.md#reproduce).

~~~sh
python3 -S -m unittest simulator.test_material_mirror
mkdir -p build/material-mirror
py=build/falling-exchange/env/bin/python
export OPENBLAS_NUM_THREADS=1
"$py" -m unittest gravity.spherical_collapse.material_mirror.test_propagation
"$py" -m gravity.spherical_collapse.material_mirror.echo --out build/material-mirror
"$py" -m gravity.spherical_collapse.material_mirror.collapse build/material-mirror/detection.csv
"$py" -m gravity.spherical_collapse.material_mirror.falling build/material-mirror/falling.csv
"$py" -m gravity.spherical_collapse.material_mirror.figure build/material-mirror
~~~
