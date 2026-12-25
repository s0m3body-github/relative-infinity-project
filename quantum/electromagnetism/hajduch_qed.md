# What would count as recovering QED with Hajduch?

The [moving-emitter study](../electron_current/radiation/moving/README.md) tests one spatial derivative in a moving clock and a regulated one-loop magnetic moment integral. It recovers the leading continuum coefficient using a supplied QED state. The [stress comparison](../electron_current/radiation/moving/derivation.md#virtual-photons-and-stress) also needs the photon contribution. A common microscopic current remains open.

A shielded magnet gives a relative electron phase. An electron trap gives a dimensionless magnetic moment. Hajduch can represent the phase classes exactly with finite local exchanges. Deriving the magnetic moment requires a law for interacting charge and light with the charge fixed independently. The gravitational clock transfer alone supplies neither the current nor its coupling strength. [Electron current and eleven-field covariance](../electron_current/README.md) · [Finite electron-current paper](../electron_current/Hajduch_Finite_Electron_Current.pdf)

Applying the electric dipole twice predicts two-photon decays in metastable atoms and the joint polarization of coincident deuterium photons. The argon discrepancy identifies a measurable limit of that nonrelativistic model. [Rates and coincidence measurements](two_photon/README.md)

## An electron collision followed by light emission

The published hydrogen experiments constrain a single choice of orbitals in two ways. The 24-orbital Coulomb calculation with electron exchange gives a $2p$ lifetime of 1.59619 ns and passes four of six elastic-to-excitation ratios. At 100 eV, 45° and 60° remain high by 3.03 and 3.32 quoted errors. Polarization in coincidence with the scattered electron tests the relative phase of the outgoing amplitudes. The independent 2004 and 2006 Stokes experiments disagree on its size near 30°. [Measurements, uncertainties and conventional predictions](../electron_current/collision_light/README.md)

For a fixed bin and a detected dipole photon, three bytes preserve the probability at every ideal polarization analyzer to 0.00340. For the specified 8.11 ps first-order observation, the on-shell frequency value gives a rate within 0.0193% of the full frequency integral. These reductions follow from ordinary atomic physics. Deriving a smaller predictive interaction requires control of virtual excitation and ionization during the collision. The electron magnetic-moment coefficient remains a separate microscopic target. [Finite bounds](../electron_current/collision_light/derivation.md) · [Next calculation and reproducer](../../repo/continuity/README.md)

## An interference measurement with a finite phase

Tonomura and colleagues sent electron waves through the hole of a shielded toroidal magnet and around its outside. Electron holography recorded their relative phase. Below the superconducting transition they found a half-fringe displacement in one specimen and zero displacement modulo a full fringe in another. Figures 6 and 7 show the odd and even cases; doubling the reconstructed phase removed the half-fringe displacement. These are published phase classes. The paper does not give a fitted standard uncertainty for these two offsets. [Tonomura et al., 1986](https://doi.org/10.1103/PhysRevLett.56.792) · [Original figures and protocol](https://stuff.mit.edu/afs/athena/course/8/8.06/spring06/handouts/Tonomura_1986.pdf)

Take an oriented network of events. Assign each link an electromagnetic phase in integer steps k modulo N, with the reverse link carrying −k. Independently changing the local phase convention at each event by sᵢ replaces kᵢⱼ with kᵢⱼ + sⱼ − sᵢ. Sum the links around the path that goes out along one arm and returns along the other. The s terms cancel exactly, so the loop phase is independent of all local phase conventions. This is the finite cyclic group ℤ/Nℤ. The electromagnetic phase is a new link variable; the rotation or boost of a gravitational reference frame is a different physical operation. Finite link transport and closed-loop observables have an established foundation in lattice gauge theory. [Wilson, 1974](https://doi.org/10.1103/PhysRevD.10.2445)

Adopt the usual electron phase coupling and the superconducting flux quantum. In SI units a flux Φ = n h/(2e), with e the positive elementary charge, contributes −eΦ/h = −n/2 turns for an electron, with the sign depending on loop orientation. Thus every even N represents the two observed phase classes exactly. This calculation assumes the flux quantization and electron coupling. Predicting which flux a particular sample traps would need a model of the sample and its preparation.

For a loop containing at most L directed link traversals, round each continuous link phase to its nearest multiple of 1/N turns in a specified gauge. Use the opposite value for a reversed link. The circular distance between the finite and reference loop phases is at most L/(2N) turns by the triangle inequality. For a target phase error ε, any even N ≥ L/(2ε) suffices. N sets numerical resolution here. The bound applies to a prescribed field and finite loop. It leaves the electron amplitudes, photon fluctuations and their dynamics to be specified.

## A measurement that a universal clock factor cannot supply

Fan and colleagues measured a single electron in a Penning trap and reported g/2 = 1.00115965218059(13). The parentheses denote a standard uncertainty of 0.00000000000013. In the ideal free-electron relation, $g/2 - 1 = \nu_a/\nu_c$, where $\nu_a$ is the difference between spin-precession and cyclotron frequencies and $\nu_c$ is the cyclotron frequency. The experiment infers the free ratio from trapped frequencies after apparatus corrections. A common local rate multiplier $f$ cancels from $(f\nu_a)/(f\nu_c)$. This makes the measurement a test of electron–photon dynamics and prevents explaining its value simply by rescaling a clock. [Fan et al., 2023](https://doi.org/10.1103/PhysRevLett.130.071801)

| Dimensionless electron anomaly aₑ = g/2 − 1 | Value | Basis |
| --- | ---: | --- |
| Published Penning-trap measurement | 0.00115965218059(13) | Experimental result |
| Leading QED term α/(2π) | 0.00116140973185 | Schwinger’s coefficient and an independent rubidium-recoil value of α |
| Independent prediction from Hajduch dynamics | Open | No finite electron–photon interaction has yet produced the coefficient in this project |

The one-loop value exceeds the measurement by approximately 0.00000175755. Comparing a leading term with a precision measurement illustrates the size of the omitted terms. A precision comparison requires higher QED orders, the smaller hadronic and weak contributions and the uncertainty in independently measured α. The input here is α⁻¹ = 137.035999206(11) from rubidium recoil; using the magnetic moment itself to set α would make the test circular. [Schwinger, 1948](https://doi.org/10.1103/PhysRev.73.416) · [Morel et al., 2020](https://doi.org/10.1038/s41586-020-2964-7) · [Precision comparison in Fan et al.](https://arxiv.org/pdf/2209.13084)

## A calculation worth asking a QED group to examine

The [relative energy concentration calculation](../energy_concentration/hajduch_energy_contraction.md) tests one proposed source of the excess spin phase against the measured anomaly linewidth. It also states the spin-dependent energy splitting that a coherent contraction mechanism would have to predict.

Start on a fixed flat patch so quantum electrodynamics can be tested before adding gravity. Specify finite electron states, photon states and their interaction. Preserve local charge conservation and unitary evolution, and show how transition probabilities refer to detector events and a chosen reference process. Fix the electron mass and charge from independent observables. Calculate the spin-dependent response to a weak magnetic field. In QED language the target is the Pauli form factor F₂(0) = aₑ, starting with the coefficient ½ of α/π. Track the errors from finite volume, spacing and electromagnetic-state truncation as those choices are refined. An inserted Pauli magnetic-moment coefficient would turn this step into a calibration. Once the flat calculation works, place the *same* matter and light on the proposed shell geometry and predict the recorded three-clock ratios, including propagation and the control of transition-specific shifts. [Local-clock hypothesis](../../gravity/static_fields/hajduch_spherical_vacuum.md#local-process-rates-without-a-fitted-clock-coefficient)

### Reproduce the finite checks

Run this block from the project directory. The two paths in the code are a mathematical check of the phase rule. Experimental inputs are identified above.

```python
from fractions import Fraction as F
from gravity.field_equations.hajduch import pi_bounds

N = 30
arms = ((0, 1, 3), (0, 2, 3))
phases = {(0, 1): 3, (1, 3): 12, (0, 2): 7, (2, 3): 8}
local = [11, 4, 27, 6]

def arm_difference(phase):
    sums = [sum(phase[i, j] for i, j in zip(path, path[1:])) for path in arms]
    return (sums[0] - sums[1]) % N

for trapped_quanta in (0, 1, 2, 3):
    field = phases.copy()
    field[0, 1] -= trapped_quanta * (N // 2)
    relabelled = {(i, j): (k + local[j] - local[i]) % N for (i, j), k in field.items()}
    assert arm_difference(field) == arm_difference(relabelled) == (trapped_quanta % 2) * (N // 2)

pi_low, pi_high = pi_bounds(10**18)
alpha_inverse = F("137.035999206")
low, high = 1/(2*pi_high*alpha_inverse), 1/(2*pi_low*alpha_inverse)
assert F("0.0011614097318518") < low <= high < F("0.0011614097318520")
```
