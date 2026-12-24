# Does a body's own gravity change how it falls?

The Earth and Moon fall toward the Sun. The Earth has more energy tied up in holding itself together. If that energy changes how hard the Earth is to accelerate, the lunar orbit shifts toward or away from the Sun and a laser pulse returns at a different time each month.

One explicit Hajduch model moves a body's material clock and its scalar gravitational field together. It preserves the reciprocal clock’s successful leading precession at Mercury. It also requires a **104.7 m monthly change in lunar distance**. Applying the published range response to **620 later Apache Point echoes** gives **−0.009 m** using the JPL orbit and **−0.073 m** using the project's orbit. Even with ten percent freedom in the binding energy and thirteen freely adjusted orbit and instrument terms, at least one of the returned pulses must miss by more than **58 m** in one-way range. This rejects the specified scalar inertia in the common-field lunar reduction. The previously studied exchange depending on the relative motion of two bodies supplies the missing momentum at first order and predicts zero excess. [Later laser observations](https://zenodo.org/records/7818557) · [Published lunar calibration](https://arxiv.org/abs/1203.2150) · [Derivation, signed amplitudes and limits of the orbital test](derivation.md#later-lunar-echoes-and-the-missing-momentum)

A pulsar lets us test what happens at the next order. Suppose a star's entire stationary energy supplies its inertia, and its own gravity draws on the same local transfer that slows a clock. Then a compact pulsar must fall faster than its inner white-dwarf companion toward a third star. Even allowing a pulsar as large as **143 km** and a highly concentrated white dwarf, the original one-transfer clock requires a difference of at least **24.85 parts per million**. The least restrictive published 95% limit is **2.60**. GR predicts zero. This inference assumes hydrostatic spherical layers, an enclosing corotating pulsar equator, the stated mass and concentration bounds, and the timing model's equivalent response of the two white dwarfs. The finite working on each shell is exact. Extending whole-energy inertia to a spinning star and converting the pulse timings to differential fall involve additional physics. [Proof and controls](derivation.md#whole-energy-inertia-and-the-pulsar) · [Archibald et al.](https://arxiv.org/abs/1807.02059) · [Voisin et al.](https://arxiv.org/abs/2411.10066)

## What the telescopes measured

| Timing reduction | Signed pulsar excess, ppm | 95% upper limit on its magnitude | Minimum one-transfer magnitude |
| --- | ---: | ---: | ---: |
| 2018, Green Bank, Arecibo and Westerbork | −1.09 ± 0.74, one error with orbital systematics | 2.60 | 24.86 |
| 2025, Nançay, low-frequency noise | +0.97, 95% interval [−0.51, +2.55] | 2.29 | 24.86 |
| 2025, Nançay, candidate planet | +0.51, 95% interval [−0.77, +1.65] | 1.46 | 24.86 |

The groups used different instruments. The two Nançay interpretations use the **same 12,474 arrivals**, with the instrumental interval specified by the authors removed. Reading the released 207,392 and 152,688 posterior samples gives absolute 95th percentiles **2.28547** and **1.46445 ppm**. The earlier, overlapping Nançay analysis reported +0.5 ± 1.8 ppm at 95%. Neither the observing count nor the number of stored samples measures the number of independent gravity experiments. [Archibald pulse files](https://zenodo.org/records/1241122) · [Nançay data, software and posterior samples](https://zenodo.org/records/13899771) · [Earlier Nançay analysis](https://arxiv.org/abs/2005.01388) · [Local archive reduction](results/timing.json)

For the 2018 data, we matched **27,110 arrivals** to the published residual, phase uncertainty and derivative archive. We allowed all 39 other timing derivatives to vary. An imposed 1 ppm differential acceleration leaves a weighted RMS of **20.80 ns**. Fitting a sinusoid at twice the inner frequency minus the outer frequency gives 24.53 ns amplitude in the remaining signal. Accounting for the removal of part of the trial sinusoid gives 34.40 ns. The authors quote about 30 ns. A one-ppm injection returns 1.00000 ppm. The tangent correction to the archived fit is +0.062 ppm. Treating arrivals individually gives a formal 0.191 ppm error, grouping by the 615 observing sessions gives 0.534 ppm and grouping by 90-day blocks gives 0.385 ppm. The empirical comparison uses the authors' orbital-harmonic systematics. A new nonlinear three-body fit would be needed to change the timing model. [Authors' signature calculation](https://github.com/aarchiba/triplesystem/blob/a6cee050cc002585349e90477e26cc275d711ab5/code-v1/k-systematics-package.ipynb) · [Reanalysis](timing.py)

![Timing signal per part per million across an orbit and the minimum predicted differential fall for one to six local transfers compared with the three reported limits](results/pulse.png)

## What can be simplified?

For this stationary shell action with whole-energy inertia, **one number about the interior** determines the ratio of gravitational to inertial mass. It is the average squared gravitational load, weighted by what each layer contributes to gravity. The original clock formula leaves this number in the fall of the body. If *every* such body must fall equally, the clock rate must lose the same fraction of its remaining rate for every added unit of load. This gives $f(u)=e^{-u}$. Any requested accuracy can be met with finite arithmetic. For loads up to $1/4$, 126 equal rational transfers suffice for one part per million in the acceleration ratio. The pulsar gives limits on such candidates, without establishing this exponential or a physical contact count. [Uniqueness, numerical certificate and physical assumptions](derivation.md#which-rate-removes-the-interior-dependence)

| Assumed clock response $f_n$ | Smallest allowed pulsar excess, ppm | Predicted spherical shadow excess over Schwarzschild |
| --- | ---: | ---: |
| One transfer | 24.8569 | +6.715% |
| Two transfers | 6.2140 | +5.166% |
| Three transfers | 2.7618 | +4.868% |
| Four transfers | 1.5535 | +4.763% |
| Five transfers | 0.9942 | +4.714% |
| Exponential | exactly zero, matched boundary | +4.627% |
| GR benchmarks | zero | zero |

With the adopted material inputs, the red-noise result requires at least four equal transfers and the candidate-planet result requires at least five. A lower bound below a limit leaves the outcome dependent on the actual stellar interior. The exponential's **+4.627%** shadow is a separate prediction under spherical, dark-interior optics. EHT's default 68% intervals are **[−17%, +1%]** with the VLTI stellar prior and **[−14%, +5%]** with Keck. The reference falls inside both. The exponential falls inside the Keck interval only. The independent physical observable adds a constraint and the two priors reuse one image. [EHT analysis, Table 2](https://arxiv.org/pdf/2311.09484) · [Calibration sensitivities and the known exponential metric](derivation.md#a-separate-ray-from-sagittarius-a)

**The same material has a driven clock test.** A change of pressure during an optical flight moves momentum across an internal surface. Timing two compact binaries then rejects the scalar-only radiation continuation. [The returning clock and the observed decays](moving_shell/kick/README.md)

**The second-order kinetic correction is now determined for a closed coasting shell.** If all exchanges are invariant under a common boost, its inertia equals its stationary energy. The original work therefore misses the required mass length $q^3/(4R^2)$. A different field work based on neighbouring rate ratios gives equal monopole fall and a different clock reading with the same material. For the example, 38 equal exterior resistance intervals bound any further change below one part per million of the empty count. [Coasting derivation, two material equations and M87 observations](moving_shell/README.md)

## Earth and Moon with the composable clock law

The squared-log exchange used for the four-dimensional clock makes a testable statement about the energy that holds a body together. Assume every closed, relaxed part of the body and its field moves with the common coasting motion. Its inertial mass in units $c=1$ is then its total rest energy $W$. Its response to an outside gravitational field can be computed independently by varying the outside clock rate $b$. [Coasting and homologous finite networks](moving_shell/derivation.md#can-motion-supply-the-missing-mass) · [Clock transfer](../../../foundations/five_dimensional_model/clock_and_fall/README.md)

For an explicit shell of coordinate radius $R$, write $x=\ln(b/f)$ for the clock drop. In units $G=c=1$ the stored energy is $W_b=R(x^2/2+T)+Jb^2 e^{-2x}/R$. The terms describe the field, the supporting rim and the standing wave. The material constants $T,J$ stay fixed. Stationarity in $x$ gives wave energy $Rx/2$. Stationarity in $R$ then gives rim energy $Rx(1-x)/2$. Adding all three gives $W_b=Rx$, and varying $b$ at equilibrium gives $\partial_b W_b=2W_{\rm wave}/b=W_b/b$. At unit outside rate the passive response equals the coasting inertia. The tests use rational examples on the stable branch $0<x<1/2$. For a general closed body the same result requires degree-one conductances, material that depends on proper dimensions and conserved internal data, and a matched boundary that scales with the body. Under $R_i,f_i\mapsto bR_i,bf_i$ every energy scales by $b$ and stationary solutions map to each other. This gives $W_{\rm stat}(b)=bW_{\rm stat}(1)$ at every binding order within those assumptions. [Finite shell and score](records.py) · [Independent response tests](../../../simulator/test_log_exchange_parity.py)

The predicted Earth-minus-Moon difference in gravitational-to-inertial mass ratio is exactly zero regardless of the supplied binding contrast. The original 17,580-point laser reduction gives $(−0.8\pm1.3)\times10^{-13}$. The signed error of the replacement and of GR is $+0.8\times10^{-13}$, or +0.62 reported errors. It passes the original two-error criterion with no lunar fit. The original translating scalar still gives $-35{,}600\times10^{-13}$ centrally and a +104.664 m monthly range term under the calibrated orbital response. [Williams, Turyshev and Boggs](https://arxiv.org/abs/1203.2150) · [Original inputs](../../../foundations/local_dynamics/contact_clock/data/lunar_fall.csv)

The later 620 APOLLO normal points on 69 nights repeat the archived reduction exactly. The new anomalous range amplitude is zero. The measured residual cosine is −9.39 ± 4.54 mm using the DE421 baseline and −73.22 ± 4.64 mm using the degree-four baseline. Both use the same 13 nuisance directions and month-clustered errors. These signed discrepancies test the additional orbital model. The same clock exterior also predicts a +4.627% shadow excess for Sgr A* under the existing emission calibration. The tighter VLTI-based interval reaches only +1%. The lunar comparison therefore repairs a specific measured failure. [Later range reduction](lunar.py) · [Independent strong-field observation](derivation.md#a-separate-ray-from-sagittarius-a)

## Reproduction

From the project root, the simulator and the shell certificates use the standard library. The measured cases return status 1 when the trial misses its stated criterion. The optical case uses a 68% comparison and has different evidential weight from the two fall tests.

~~~sh
python3 -S -m unittest simulator.test_strong_fall
python3 -S -m simulator check --case j0337-reciprocal-fall --json
python3 -S -m simulator check --case lunar-scalar-inertia --json
python3 -S -m simulator check --case lunar-log-exchange --json
python3 -S -m simulator check --case sgra-universal-clock-shadow --json
~~~

The following commands rebuild the research outputs with Python 3.11 or newer. The timing program uses NumPy and optionally Matplotlib, and verifies all four original files against the hashes released by the two archives. The later lunar check uses the project's lunar astronomy environment or Astropy, PyERFA and NumPy with the shared APOLLO files. The 2018 release credits Archibald et al. under CC BY-SA 4.0. The APOLLO release credits Colmenares et al. under CC BY 4.0. The Nançay release credits Voisin et al. and includes their timing and analysis code.

~~~sh
python3 -m gravity.compact_binary.strong_fall.timing --fetch --archive build/strong-fall --out build/strong-fall/timing.json --figure build/strong-fall/pulse.png
python3 -m gravity.compact_binary.strong_fall.lunar --out build/strong-fall/lunar.json
~~~

The reductions are retrospective. The stored quantities identify which inputs came from experiment, which were adopted as material assumptions and which force law each result tests. [Research protocol](protocol.md) · [Physical derivation](derivation.md) · [Laser results](results/lunar.json) · [Case inputs and signs](limits.csv)
