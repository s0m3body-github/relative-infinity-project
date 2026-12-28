# Can the same physical object make a clock and a ruler?

[Forecast](field-plan.md) · [Local evolution](../../simulator/present/field.py) · [Field data](field.json) · [Detector correction](receiver-plan.md) · [Replay](receiver.json)

The earlier [light-clock construction](../../simulator/candidates/README.md#can-a-speed-limit-determine-clocks-length-and-simultaneity) required equal return counts along two arms to infer the length of one. Here a localized complex field supplies both a phase and two material edges. We ask how the same object changes on the move. No term in the update sets its moving width, phase rate or echo time.

This is an established class of nonlinear scalar fields. For the polynomial potential and localized solutions see [Bowcock, Foster and Sutcliffe, §2](https://arxiv.org/pdf/0809.3895#page=4). The special assumption is visible at the start. In the continuum all parts of the material field have one characteristic speed $u$. A separate light signal has speed one. We compare $u=1$ and $0.9$. The time $t$ labels the candidate rest lattice.

## Derive the travelling clock

Use dimensionless units with the linear oscillator frequency set to one. Write $\rho=|\psi|^2$. The potential is $\rho-\rho^2+\rho^3$ and the evolution is

$$
\psi_{tt}-u^2\psi_{xx}+(1-2\rho+3\rho^2)\psi=0.
$$

Try a real localized amplitude $F(y)$ with $y=x-vt$ and phase $\nu t-kx$. The imaginary part of the equation gives $u^2k=v\nu$. Write $f^2=1-v^2/u^2$, $\omega=\nu f$ and $a^2=1-\omega^2$. The real part after setting $z=y/(uf)$ becomes

$$
F_{zz}=a^2 F-2F^3+3F^5,\qquad
F_z^2=a^2F^2-F^4+F^6 .
$$

The second identity follows by integration from infinity. On the decaying branch $0<a<1/2$ direct substitution gives

$$
F^2(z)=\frac{2a^2}{1+\sqrt{1-4a^2}\cosh(2az)} .
$$

Compare the same member of the family at each speed. One way to fix it is conserved charge. The density proportional to $\operatorname{Im}(\psi^*\psi_t)=\nu F^2$ integrates to $u\omega\int F^2 dz$, independent of $v$ for fixed $a$. We have supplied a travelling preparation. Dynamical formation or acceleration onto this branch is a further problem.

The [launch study](launch/README.md) subsequently tested the acceleration step. The pulse can leave a moving clock and diffuse matter in the same field. Comparing its rate with the original branch assumes the clock has retained the relevant charge.

At a fixed material point $y$, phase advances at $\nu-kv=\omega f$. Choose the two edges where the intensity equals half the rest peak. Their separation is $f W_0$ with

$$
W_0=\frac{u}{a}\operatorname{acosh}\left(2+\frac{1}{\sqrt{1-4a^2}}\right).
$$

Thus the moving phase rate and width both scale by $f$. A ray sent right from the left edge, reflected at the right and read again on the left takes time $2fW_0/(1-v^2)$. In units of the rest phase accumulated on this trip the reading is

$$
\mathcal R=\frac{1-v^2/u^2}{1-v^2}.
$$

At matched speeds it equals one. At $v=0.6$ and $u=0.9$ it is about 0.868056. A moving phase can slow while the optical test fails. Matching the characteristic speeds is doing physical work. Demanding this result for independent forms of matter and binding remains a much stronger condition.

## Give the lattice an actual update

Take a common site pitch and tick $h$. Store two complex values at each site. With $G_j^m=1-2|\psi_j^m|^2+3|\psi_j^m|^4$, use

$$
\psi_j^{m+1}=
\frac{2(1-u^2)\psi_j^m+u^2(\psi_{j-1}^m+\psi_{j+1}^m)}
{1+h^2G_j^m/2}-\psi_j^{m-1}.
$$

The restoring term uses the mean of the on-site past and future fields. The denominator is positive. Each step reads only one neighbour in either direction. A causal implementation keeps old values available until their consumers have read them. [Testing this choice](order.md#a-preferred-lattice-can-outlive-a-global-scheduler) exposes a counterexample when a sweep overwrites its inputs.

For an infinitesimal plane wave,

$$
\cos(\Omega h)=\frac{1-u^2+u^2\cos(kh)}{1+h^2/2}.
$$

The low-frequency limit tends to $\Omega^2=1+u^2k^2$. At finite pitch a frequency and a wave number enter separately. In the matched case, $h=1/64$ and $k=24\pi/64$ the measured weak-wave frequency is lower than the continuum value by $6.95\times10^{-5}$ in these units. All eight turning-point checks agreed with the discrete formula to $3.24\times10^{-12}$. A physical pitch could in principle be exposed by comparing propagation with calibrated matter. The experiment supplies no physical pitch or stability claim beyond the branch and runs tested.

## What was measured in the simulations

The initial two layers sample the analytic travelling wave. Evolution proceeds to $t=24$ with periodic boundaries at ±64. The measured region cannot receive a wrapped disturbance. We tested both shapes, both material speeds, five signed velocities and four pitches. Two kinds of evidence must stay separate.

**Exterior reconstruction.** Interpolate the fixed intensity crossings, local phases and the two intersections with rays. Unwrap phase using the stored time series. The observer at a single site has no such archive. The table gives moving echo phase divided by the rest run at the same pitch, at $a=0.4$, $v=+0.6$.

| Matter speed | 1/8 | 1/16 | 1/32 | 1/64 | Continuum |
|---|---:|---:|---:|---:|---:|
| 1 | 0.996971 | 0.999242 | 0.999811 | 0.999953 | 1 |
| 0.9 | 0.865253 | 0.867363 | 0.867884 | 0.868013 | 0.868056 |

At the finest matched pitch the centre rate ratio was 0.79996948, the width 3.94675963 against 3.94658784, and the spatial phase slope −0.68739068 against −0.68738635. For every matched moving series all four absolute errors against the analytic calibration decreased with each refinement. This is a finite convergence check. The initial solution contains the target shape. The dynamics tests whether it persists.

**Local return.** The emitter is placed at the first occupied site. The probe copies its launch phase, moves one site per tick and reverses at the first outside sample. The original sensor accepted the next outside sample as a return. For **26 of 80** preparations it was still outside the right edge. All 26 had negative velocity. The smooth interpolation and the first summary's checks failed to expose this error. The raw local readings are preserved in [field.json](field.json).

At $a=0.4$, $v=-0.6$, $u=1$, $h=1/64$, the probe reflected at 2.46875. It was still outside at 2.484375, entered at 2.5 and reached the opposite edge at 12.359375. The [revised probe](../../simulator/present/receiver.py) remembers one bit on the return leg. It must see an inside sample before it can accept an outside one. The right edge caused zero false returns in the replay. All 54 formerly correct readings survived unchanged.

A returning detector whose only new input is inside or outside must respond differently to an outside sample depending on whether it has re-entered. That requires at least two states during the return. One bit suffices for a connected body crossed in this manner. This memory claim assumes no independent side label or flight timer. A more general field may split, lose the probe or require further memory.

| Worst absolute phase error modulo one turn, radians | 1/8 | 1/16 | 1/32 | 1/64 |
|---|---:|---:|---:|---:|
| First probe | 2.9863 | 2.9720 | 2.8936 | 2.8889 |
| With re-entry memory | 0.4462 | 0.2117 | 0.1042 | 0.0609 |

The packet compares phase modulo one turn. It has no cycle counter. Its threshold response, launch site, passive phase reference, propagation and detector coupling are idealizations. A complete material receiver would need a source of work, recoil, storage and an independent rest calibration. These simulations do not establish Lorentz symmetry for all physical interactions.
