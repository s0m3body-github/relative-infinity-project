# When does a stationary record start giving wrong answers?

**Relative Infinity™ · 25 December 2026 · Prospective protocol**

Martin Hajduch proposed these four tests after the [single-use calculation](isolation.md). The first-use results and earlier failures are known. Freeze the following before running the new calculations. No empirical claim or change to the interaction kernels.

## 1. Repeat the reading first

Use the [same world](isolation-protocol.md) with $v=1/3$. Keep the reference, both its mode pairs, the exported blank, original body and previous probes. Supply a separate coherent source of action two, empty collector and stationary target on the same kind of dedicated links per read. All are present at initialization. Use the same launch geometry with centres separated by 64 time units. No phase resets, label-dependent decisions, observed values or interventions during evolution. Inspect a sequence of six readings of the nominal zero and nine, with 18 a recurrence control. Compare the first two reads over the alphabet 0–17. Distinguish the stationary position, auxiliary amplitude, collector action and target momentum.

For real amplitudes and identical full contacts let $U$ act in source, auxiliary, collector order. Put $a=U_{31}, b=U_{21}, r=U_{22}$. Test $U_{32}=b$, $b^2=(1-a)(1-r)$, orthogonality and

$$N_C^{(j)}=2[1-(1-a)r^{j-1}]^2.$$

Expect convergence to 2 for $|r|<1$. Check the identity through 64 iterations, including signed amplitudes. Keep reversed source phase and absent second source as controls on coherent addition and stored energy. At nine the second collector alone should obtain two units even with the second source dark. A uniform time shift must preserve the outcome.

| Nominal old writes | Collector actions for six slow readings, within 0.0001 | Target speeds |
|---|---|---|
| 0 | 0.05944, 2.60577, 1.90448, 2.01656, 1.99718, 2.00048 | All 1/3 |
| 9 | 0, 2, 2, 2, 2, 2 | 0 followed by five at 1/3 |

A false positive after nine tests the reader. A change of position or first-body state would contradict the proposed explanation.

## 2. Clear the auxiliary by export

Send a fresh empty carrier through the auxiliary at speed $u$ after a read and before the next, using the existing exchange. Count its initial kinetic energy, outgoing state and everything left in the apparatus. Expect the amplitude multiplier $\cos(\pi/(2u))$ and zero force. Test $u=1$, both endpoints $0.997,1.003$ and alternating endpoints. Include $u=1/2$ as a deliberately ineffective clearing attempt (sign flip, retained action).

Check the proposed residual amplitude of about 0.00775995 from the [previous rigorous margins](observer-isolation-margin.json) using unrounded bounds. For independently variable cleared cycles at $|u-1|\le0.003$, predict correct zero versus nonzero decisions for every finite number of separated reads with enough supplies. Require an invariant amplitude interval by induction, including arbitrary ±1% old active actions, unknown primary phase ±0.030° and common probe misplacement ±0.001 per use. Test the prepared endpoints in trajectories. Fixed real operating modes, exact speeds of the probes and ideal isolation are conditions. No replenishment by fiat.

## 3. Disturb the stored position

Use the auxiliary before reading. Install each seed with a prepared unit-speed carrier by full exchange, then a different unit mass with real amplitude $\sqrt2$ and speed magnitude $1/3$, then an empty unit-speed clearing carrier. All are separate links. Alternate $+i\epsilon,-i\epsilon$ with $\epsilon=0.001$, both disturbing carriers moving to the right. Keep them separated, check clearance and retain outgoing modes, energies and momenta. The seed itself costs $10^{-6}$ action. With $F(m)=2K(m)/\pi-1$ (parameter convention) expect

$$m=36\pi\sqrt2\,\epsilon,\quad F(m)+F(-m)=9m^2/32+O(m^4)>0\quad(0<|m|<1).$$

Check $m\simeq0.15994379$, shifts $+0.04403925,-0.03674471$ and pair sum $+0.00729454$ within $10^{-7}$ in a separate calculation. Test the quadratic limit by halving the seed and compare exact series and quadrature. A right-moving pair should leave a stationary, auxiliary-empty reference displaced forward. Reversing propagation should reverse the displacement, real seeds give zero, and separate matched pairs from opposite sides cancel. Reverse the order of the signs as well.

After one nominal old write test 0 through 5 pairs before reading. Expect still targets at 0 and 1, moving at 4 and 5. Determine the first false positive, leaving 2 and 3 open. Check whether a subsequent clean read with physical clearing repeats the wrong answer. Separate an actual change in position from a corrupted reader. Retain the same slow threshold $1/24$ throughout.

## 4. Decision despite exact ambiguity

With common old gain 0.99 for labels nine and ten put $c_9=\cos5.8^\circ,\ c_{10}=\cos14^\circ$ and

$$\tan\eta_*=(c_9-c_{10})/[\sqrt{255}(c_9+c_{10})].$$

Predict equal scattering coefficients and positions for $+\eta_*$ at nine and $-\eta_*$ at ten, $\eta_*\approx0.04488702372^\circ$ and $D\approx-0.1376295981$ (within $10^{-8}$). Require an exact argument and independent numerical comparison. Allow the unknown primary phase to vary between hypotheses. Keep the primary modes outside the auxiliary reader. The obstruction concerns position alone.

With ±0.045° phase, ±1% active action, ±0.001 common misplacement and a clean auxiliary, test the proposed bounds $N_0>0.04188$ and $N_{1\ldots17}<0.03666$. Enclose the continuous intervals, refining both integration and parameter ranges with outward rounding. Use the angular distance bound $S\ge\cos P$ where $P\le\pi$. Report separately whether the stated numerical bounds and the weaker decision inequalities hold. A straddling enclosure is unresolved. Also test whether ±0.02% clearing speed would suffice in this wider phase range. Do not extrapolate the ±0.30% guarantee without proof.

## Verification and failure rules

Use the shared scheduler on Brain, D1 and D2. Compare reduced rotation matrices against directly integrated contacts, checking identities and recurrence within $10^{-8}$. Compare full autonomous trajectories against reduced results and a separate simultaneous Hamiltonian ODE for the main comparisons, endpoints and adverse controls. Require inter-solver differences below $5\times10^{-5}$ at common cuts. Start symmetric split refinement at 128 and 256 steps per unit, doubling through 8192 if needed. Require changes of position, collector action and target speed below $10^{-5}$ and agreement with their reduced predictions within $10^{-5}$. Require peak absolute energy residual below $2\times10^{-5}$, momentum below $10^{-9}$ and total mode action below $10^{-8}$. Require residual reference speed below $5\times10^{-7}$ at quiet cuts and original body agreement within $10^{-7}$ after reset and fresh writes. Monitor the outward blank. Flag unfinished contacts and threshold differences below $10^{-5}$ in barrier energy. Keep every rejected level, failed job and contradicted value. The proofs concern exact dynamics. Numerical agreement is internal replication only.
