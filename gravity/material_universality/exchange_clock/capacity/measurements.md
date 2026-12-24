# One inertial calibration, several instruments

Keep the positive band of [the exchange model](lorentz.md). For an object of known inertial mass $m_i$ fix $x=m_ic^2T/\hbar$ and solve for its rest phase $a$. Assign the potential-dependent work $W(a)$ in units of $\hbar/T$ per unit of $\Phi/c^2$. The potential increases upward. In a weak static field at small momentum,

$$\Omega=a+W(a)\Phi/c^2+b^2/[2x(a)]+\cdots .$$

Hamilton's equations give acceleration $-(W/x)\nabla\Phi$. At fixed momentum the derivative with respect to the rest phase is the ratio of a weak clock gap to its resting gap. With $v/c=b/x$ to leading order it reads

$$1+W'(a)\Phi/c^2-x'(a)v^2/(2c^2).$$

This distinguishes the **weight of the whole atom**, $W/x$, from **the clock response**, $W'$. All comparisons treat each atom, ion or neutron as one carrier. The surrounding field is imposed and each lab is assumed at rest in the update frame. The trials supply no microscopic derivation of the carriers, terrestrial field or preferred velocity. The inferred times are conditional thresholds for a cycle of this model. They are neither detections of discreteness nor bounds on arbitrary finite capacity.

## Falling and orbiting rubidium

For differential fall use twice the difference in $W/x$ divided by the sum, in the order 85 minus 87. [Asenbaum et al.](https://arxiv.org/abs/2005.11624) give $(1.6\pm1.8_\mathrm{stat}\pm3.4_\mathrm{sys})10^{-12}$. Use the [prior criterion](../cadence.py) of 1.96 combined errors in quadrature. A prediction of zero is −0.416 combined errors from the measurement.

For an eccentric orbit $v^2/2+\Phi$ is constant to Kepler order. The fractional anomaly in the periodic clock modulation is $(W'+x')/2-1$ with an externally fixed potential. [Fathollahi et al.](https://doi.org/10.1016/j.heliyon.2023.e13178) report $(0.23\pm1.34)10^{-3}$ across 6,640 clock-days. We use the combined estimate once. If the potential is inferred with the same response as a falling Rb-87 atom, replace $W'$ by $W'/(W/x)_{87}$. That sensitivity case illustrates the need to model the gravity calibration separately. It is not a reconstruction of satellite tracking. [GPS and laboratory inputs](../../../clock_state_weight/README.md)

First crossings of 1.96 quoted errors with one exchange per cycle, in seconds, from [the paired comparison](rubidium.py) are given below. A dash means exact cancellation within this approximation.

| Work assignment | Rb isotope contrast | GPS, external potential | GPS, Rb meter |
| --- | ---: | ---: | ---: |
| Rest phase $W=a$ | $1.99736\,10^{-31}$ | $6.1453\,10^{-28}$ | $5.3228\,10^{-28}$ |
| Inertial mass $W=x$ | — | $4.3454\,10^{-28}$ | $4.3454\,10^{-28}$ |
| Compensated $W=2a-x$ | $1.41235\,10^{-31}$ | — | $7.5570\,10^{-28}$ |

Weighting by inertia gives common fall by construction and retains an observable moving-clock defect. The compensated option cancels the external-potential GPS anomaly algebraically, while worsening differential fall. There is no independent evidence for that cancellation. For the [Rb-87 lower-minus-upper hyperfine test](https://doi.org/10.1088/0256-307X/37/4/043701) the first-order prediction is $(h_{\rm P}\nu/m_i c^2)(x'-W'/(W/x))$. The inertia option gives zero against $(0.9\pm2.7)10^{-10}$. At its lithium threshold its GPS anomaly is $0.00742\,10^{-3}$, or −0.166 quoted errors. The model can fit these summaries for sufficiently short cycles. They do not select a positive cycle length.

## Relativistic ions and a raised optical clock

[Botermann et al.](https://arxiv.org/abs/1409.7951) interrogated stored lithium ions with parallel and antiparallel lasers at about $0.338c$. The [existing reduction](../../../../synthesis/relativity/parity/clocks.py) uses the frequency ratio to fix the velocity class, and the square root of the normalized frequency product minus one for the independent clock reading. With zero laser-error correlation it is $+1.4745\pm2.3003$ parts per billion. Keep ordinary optical propagation and Doppler factors. Solve the exact group velocity for $b$ and predict $\partial_a\Omega/\sqrt{1-(v/c)^2}-1$. At the single-exchange isotope boundary this is −0.000254 ppb, or −0.641 quoted errors, practically the same as the standard zero. Ion masses use neutral atomic masses less one electron, neglecting ionization energy.

| Mixing schedule | Rb limit for $W=a$ in s | Lithium crossing at two errors in s |
| --- | ---: | ---: |
| One exchange | $1.99736\,10^{-31}$ | $2.21484\,10^{-29}$ |
| 24 equal | $4.79366\,10^{-30}$ | $5.31562\,10^{-28}$ |
| 24 increasing linearly | $7.88045\,10^{-31}$ | $8.73851\,10^{-29}$ |
| 24 decreasing geometrically | $2.37322\,10^{-31}$ | $2.63162\,10^{-29}$ |

For uniform mixing, increasing $n$ only raises the allowed whole cycle in proportion to $n$. The allowed elementary duration $T/n$ stays fixed. The isotope limit disappears for $W=x$. The lithium test still applies. These are separate comparisons using [the same band](boost.py), with thresholds computed on its low-phase branch. No joint confidence interval is inferred.

In the [33 cm optical clock comparison](https://doi.org/10.1126/science.1192720), the observed fractional increase is $(4.1\pm1.6)10^{-17}$. For a fixed external field the phase, doubled and zero couplings predict 3.5983, 7.1966 and 0 in those units. Signed prediction-minus-observation scores are −0.314, +1.935 and −2.563. This reading alone has limited power against doubling.

## Neutron spectroscopy

The [finite mirror experiment](quantum.md) tests the approach to a wave equation. The physical frequency comparison here uses its **low-energy limit** and does not simulate a microscopic terrestrial lattice. For a mirror with a linear potential above it, use the positive magnitudes $z_j$ of Airy zeros,

$$\nu_{ij}=\left(\frac{m_i g^2}{8\pi^2 h_{\rm P}}\right)^{1/3}(z_j-z_i)(W/x)^{2/3},$$

where $m_i$ here denotes the inertial neutron mass and $h_{\rm P}$ is Planck's constant. Use the independent PF2 gravity 9.80507 m/s² for 2012 and 2018 and the adjacent corner-cube result 9.804925 m/s² for 2021. Retain the [eight fitted readings](../../../quantum_exchange/measurements.csv), their correlations in origin and the [original protocol and systematic cautions](../../../quantum_exchange/README.md).

With $W=a$ at the Rb boundary, $W=x$, and the ideal continuum, the first seven signed scores in table order agree to the shown precision, namely −0.978, −1.060, +0.318, +0.291, +0.300, +0.723 and +0.722. The [2021 fitted 1→6 transition](https://arxiv.org/abs/2301.08583) is $972.81\pm0.12$ Hz. All three predict 972.340 Hz, a residual of −0.470 Hz or −3.92 quoted statistical errors. Keep the discrepancy. It is shared with the ideal reference and cannot identify the microscopic mechanism. The earlier finite-difference calculation has its own discretization error and remains a separate control.

With a fixed external field, $W=2a$ predicts 1543.49 Hz for that line at the Rb boundary. If the gravity meter also doubles its response, the common multiplier cancels when inferring $g$. A zero coupling gives no gravitationally bound spectrum on the half-line. The code records absent predictions for this branch. Neither an uncalibrated field rescaling nor removal of a transition is a valid repair.

[Runs and evidence](runs.md) · [Research conclusions](README.md)
